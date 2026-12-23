#!/usr/bin/env python3
"""
Standalone Web Server for Microbiome, QIIME 2, PICRUSt2 & AMR Figure Studio.
Supports BOTH:
  1. Raw FASTQ / FASTA -> Trimming -> QIIME 2 -> SILVA 138 -> Optional PICRUSt2 -> All CSVs + Figures
  2. Preprocessed CSV / TSV Tables -> Instant 300/600-DPI PNG + Vector PDF Figures
"""

import os
import sys
import json
import base64
import mimetypes
from urllib.parse import urlparse, parse_qs
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler

APP_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, APP_DIR)
import figure_engine as fe
import bioinfo_pipeline as bp

PORT = int(os.environ.get("PORT", "8550"))


def serialize_pipeline_result(result, csv_summaries=None):
    figs_out = []
    for f in result["figures"]:
        stats_preview = []
        stats_csv_b64 = ""
        if f["stats_df"] is not None and not f["stats_df"].empty:
            stats_preview = f["stats_df"].head(8).fillna("").to_dict(orient="records")
            stats_csv_b64 = base64.b64encode(f["stats_df"].to_csv(index=False).encode("utf-8")).decode("ascii")
        figs_out.append({
            "id": f["id"],
            "title": f["title"],
            "filename": f["filename"],
            "png_b64": base64.b64encode(f["png"]).decode("ascii"),
            "pdf_b64": base64.b64encode(f["pdf"]).decode("ascii"),
            "stats_csv_b64": stats_csv_b64,
            "stats_preview": stats_preview,
        })

    csvs_out = []
    if csv_summaries:
        for item in csv_summaries:
            csvs_out.append({
                "filename": item["filename"],
                "rows": item["rows"],
                "cols": item["cols"],
                "csv_b64": base64.b64encode(item["csv_bytes"]).decode("ascii"),
                "preview": item["preview"],
            })

    return {
        "ok": True,
        "figures": figs_out,
        "csv_tables": csvs_out,
        "warnings": result["warnings"],
        "schema": result["schema"],
        "zip_b64": base64.b64encode(result["zip_bytes"]).decode("ascii") if result["figures"] else "",
    }


class StudioHandler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):
        sys.stdout.write(f"[WebApp] {self.address_string()} - {fmt % args}\n")

    def _send_json(self, payload, status=200):
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        parsed = urlparse(self.path)
        path = parsed.path

        if path in ("/", "/index.html"):
            html_path = os.path.join(APP_DIR, "templates", "index.html")
            data = open(html_path, "rb").read()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return

        if path.startswith("/sample_data/"):
            fname = os.path.basename(path)
            fpath = os.path.join(APP_DIR, "sample_data", fname)
            if os.path.isfile(fpath):
                data = open(fpath, "rb").read()
                ctype = mimetypes.guess_type(fpath)[0] or "application/octet-stream"
                self.send_response(200)
                self.send_header("Content-Type", ctype)
                self.send_header("Content-Disposition", f'attachment; filename="{fname}"')
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

        if path == "/api/health":
            self._send_json({"ok": True, "service": "Microbiome & AMR Figure Studio"})
            return

        if path == "/api/capabilities":
            caps = bp.get_capabilities()
            self._send_json({"ok": True, "capabilities": caps})
            return

        if path == "/api/seq_job/status":
            qs = parse_qs(parsed.query)
            jid = (qs.get("job_id") or [""])[0]
            with bp.JOBS_LOCK:
                job = bp.JOBS.get(jid)
            if not job:
                self._send_json({"ok": False, "error": "Job ID not found."}, status=404)
                return
            resp = {
                "ok": True,
                "job_id": jid,
                "state": job["state"],
                "step_pct": job["step_pct"],
                "current_step": job["current_step"],
                "logs": job["logs"][-120:],
                "error": job["error"],
            }
            if job["state"] == "done" and job["fig_res"] is not None:
                resp["result"] = serialize_pipeline_result(job["fig_res"], job["csv_summaries"])
            self._send_json(resp)
            return

        self.send_error(404, "Not Found")

    def do_POST(self):
        path = self.path.split("?")[0]
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length) if length > 0 else b"{}"

        try:
            req = json.loads(raw.decode("utf-8"))
        except Exception as e:
            self._send_json({"ok": False, "error": f"Invalid JSON request: {e}"}, status=400)
            return

        options = req.get("options", {})

        # ----------------------------------------------------------------------
        # MODE 1: RAW FASTQ / FASTA -> QIIME 2 -> SILVA 138 -> PICRUSt2
        # ----------------------------------------------------------------------
        if path == "/api/seq_job/start":
            md_info = req.get("metadata")
            seq_list_raw = req.get("seq_files") or []
            ast_info = req.get("ast_table")
            params = req.get("params") or {}

            if not md_info or not md_info.get("b64"):
                self._send_json({"ok": False, "error": "Sample Metadata CSV/TSV is required for sequence analysis."}, status=400)
                return
            if not seq_list_raw:
                self._send_json({"ok": False, "error": "Please upload at least one FASTQ, FASTA, or .ZIP sequence file."}, status=400)
                return

            md_tuple = (md_info.get("name", "metadata.csv"), base64.b64decode(md_info["b64"]))
            seq_tuples = [(item["name"], base64.b64decode(item["b64"])) for item in seq_list_raw if item.get("b64")]
            ast_tuple = (ast_info.get("name", "ast.csv"), base64.b64decode(ast_info["b64"])) if (ast_info and ast_info.get("b64")) else None

            job_id = bp.start_sequence_job(md_tuple, seq_tuples, ast_tuple=ast_tuple, params=params)
            self._send_json({"ok": True, "job_id": job_id})
            return

        if path == "/api/seq_job/demo":
            params = req.get("params") or {}
            sdir = os.path.join(APP_DIR, "sample_data")
            md_p = os.path.join(sdir, "demo_seq_metadata.csv")
            fa_p = os.path.join(sdir, "demo_16s_sequences.fasta")
            ast_p = os.path.join(sdir, "isolate_ast_profiles.csv")
            if not os.path.isfile(fa_p) or not os.path.isfile(md_p):
                self._send_json({"ok": False, "error": "Demo FASTA files not found in sample_data/."}, status=404)
                return
            md_tuple = ("demo_seq_metadata.csv", open(md_p, "rb").read())
            seq_tuples = [("demo_16s_sequences.fasta", open(fa_p, "rb").read())]
            ast_tuple = ("isolate_ast_profiles.csv", open(ast_p, "rb").read()) if os.path.isfile(ast_p) else None
            job_id = bp.start_sequence_job(md_tuple, seq_tuples, ast_tuple=ast_tuple, params=params)
            self._send_json({"ok": True, "job_id": job_id})
            return

        # ----------------------------------------------------------------------
        # MODE 2: PREPROCESSED CSV / TSV -> INSTANT FIGURES
        # ----------------------------------------------------------------------
        if path == "/api/demo":
            sdir = os.path.join(APP_DIR, "sample_data")
            files_dict = {
                "metadata": ("sample_metadata.csv", open(os.path.join(sdir, "sample_metadata.csv"), "rb").read()),
                "asv_table": ("asv_counts_with_taxonomy.csv", open(os.path.join(sdir, "asv_counts_with_taxonomy.csv"), "rb").read()),
                "picrust_pathways": ("picrust2_pathways.tsv.gz", open(os.path.join(sdir, "picrust2_pathways.tsv.gz"), "rb").read()),
                "picrust_ko": ("picrust2_ko.tsv.gz", open(os.path.join(sdir, "picrust2_ko.tsv.gz"), "rb").read()),
                "ast_table": ("isolate_ast_profiles.csv", open(os.path.join(sdir, "isolate_ast_profiles.csv"), "rb").read()),
            }
            try:
                res = fe.run_full_pipeline(files_dict, options=options)
                self._send_json(serialize_pipeline_result(res))
            except Exception as e:
                self._send_json({"ok": False, "error": str(e)}, status=500)
            return

        if path == "/api/generate":
            uploaded = req.get("files", {})
            files_dict = {}
            for key, info in uploaded.items():
                if info and info.get("b64"):
                    files_dict[key] = (info.get("name", f"{key}.csv"), base64.b64decode(info["b64"]))

            if not files_dict:
                self._send_json({"ok": False, "error": "Please upload at least Metadata (for 16S/PICRUSt2) or an Isolate AST CSV table."}, status=400)
                return

            try:
                res = fe.run_full_pipeline(files_dict, options=options)
                if not res["figures"]:
                    msg = "; ".join(res["warnings"]) if res["warnings"] else "No matching figures could be generated from the uploaded file combination."
                    self._send_json({"ok": False, "error": msg}, status=400)
                    return
                self._send_json(serialize_pipeline_result(res))
            except Exception as e:
                self._send_json({"ok": False, "error": str(e)}, status=500)
            return

        self.send_error(404, "Endpoint not found")


if __name__ == "__main__":
    server = ThreadingHTTPServer(("0.0.0.0", PORT), StudioHandler)
    print("============================================================")
    print(" Microbiome, QIIME 2, PICRUSt2 & AMR Figure Studio running:")
    print(f"   Local URL:   http://localhost:{PORT}")
    print("============================================================")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down server.")
        server.server_close()
