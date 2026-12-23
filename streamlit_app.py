#!/usr/bin/env python3
"""
Streamlit Entrypoint for Microbiome, QIIME 2, PICRUSt2 & AMR Publication Studio.
Supports:
  - Tab 1: Raw FASTQ / FASTA -> QIIME 2 + SILVA 138 + PICRUSt2 -> CSVs & Figures (when QIIME 2 is installed on host)
  - Tab 2: Preprocessed CSV / TSV -> Instant 300/600-DPI Figures (works everywhere, including 1-GB Streamlit Cloud)
"""

import os
import time
import streamlit as st
import figure_engine as fe
import bioinfo_pipeline as bp

APP_DIR = os.path.dirname(os.path.abspath(__file__))
SAMPLE_DIR = os.path.join(APP_DIR, "sample_data")

st.set_page_config(page_title="Microbiome, QIIME 2 & AMR Studio", layout="wide")
st.title("Microbiome, QIIME 2, PICRUSt2 & AMR Publication Studio")

caps = bp.get_capabilities()

tab_seq, tab_csv = st.tabs([
    "1. Raw FASTQ / FASTA -> QIIME 2 & PICRUSt2 -> CSVs & Figures",
    "2. Preprocessed CSV / TSV Tables -> Instant Figures"
])

def render_outputs(res, csv_summaries=None):
    for w in res["warnings"]:
        st.warning(w)
    if res["figures"]:
        st.success(f"Generated {len(res['figures'])} publication figures" + (f" and {len(csv_summaries)} CSV tables!" if csv_summaries else "!"))
        st.download_button(
            "Download Complete Bundle: Figures (PNG + PDF) + All CSV Results (.ZIP)",
            data=res["zip_bytes"],
            file_name="Complete_Microbiome_Results_and_Figures.zip",
            mime="application/zip",
            type="primary",
        )
        if csv_summaries:
            with st.expander(f"Download Individual CSV Result Tables ({len(csv_summaries)} tables)", expanded=True):
                cols = st.columns(3)
                for i, item in enumerate(csv_summaries):
                    cols[i % 3].download_button(
                        f"{item['filename']} ({item['rows']} rows)",
                        data=item["csv_bytes"],
                        file_name=item["filename"],
                        mime="text/csv",
                        key=f"csv_{i}_{item['filename']}"
                    )
        for fig in res["figures"]:
            st.subheader(fig["title"])
            st.image(fig["png"], use_container_width=True)
            c1, c2, _ = st.columns([1, 1, 4])
            c1.download_button("Download PNG", data=fig["png"], file_name=f"{fig['filename']}.png", mime="image/png", key=f"s_png_{fig['id']}_{time.time()}")
            c2.download_button("Download PDF", data=fig["pdf"], file_name=f"{fig['filename']}.pdf", mime="application/pdf", key=f"s_pdf_{fig['id']}_{time.time()}")
            st.divider()

with tab_seq:
    if not caps["has_qiime2"]:
        st.warning("QIIME 2 is not installed on this cloud container (Streamlit Community Cloud limits containers to 1 GB RAM). Run `./start_webapp.sh` or `streamlit run streamlit_app.py` on your Linux workstation/server to execute raw FASTQ/FASTA -> QIIME 2 + PICRUSt2 jobs, or switch to **Tab 2** to generate figures from CSV/TSV tables.")
    else:
        st.info("QIIME 2 + SILVA 138" + (" + PICRUSt2" if caps["has_picrust2"] else "") + " detected and ready.")
        c_left, c_right = st.columns([1, 2])
        with c_left:
            s_meta = st.file_uploader("Sample Metadata (CSV/TSV)", type=["csv", "tsv", "txt"], key="seq_md")
            s_files = st.file_uploader("FASTQ / FASTA / .ZIP Files", type=["fastq", "fq", "fasta", "fa", "fna", "gz", "zip", "tgz"], accept_multiple_files=True)
            s_ast = st.file_uploader("Isolate AST CSV (optional)", type=["csv", "tsv"], key="seq_ast")
            p_f = st.text_input("Forward 5' Primer (optional)", value="")
            p_r = st.text_input("Reverse 5' Primer (optional)", value="")
            run_pic = st.checkbox("Run PICRUSt2 Functional & Resistome Pipeline", value=False)
            b1, b2 = st.columns(2)
            start_seq = b1.button("Run Full Pipeline", type="primary", use_container_width=True)
            demo_seq  = b2.button("Run FASTA Demo", use_container_width=True)

        with c_right:
            if start_seq or demo_seq:
                if demo_seq:
                    md_t = ("demo_seq_metadata.csv", open(os.path.join(SAMPLE_DIR, "demo_seq_metadata.csv"), "rb").read())
                    seq_t = [("demo_16s_sequences.fasta", open(os.path.join(SAMPLE_DIR, "demo_16s_sequences.fasta"), "rb").read())]
                    ast_t = ("isolate_ast_profiles.csv", open(os.path.join(SAMPLE_DIR, "isolate_ast_profiles.csv"), "rb").read())
                else:
                    if not s_meta or not s_files:
                        st.error("Upload both Sample Metadata and at least one FASTQ/FASTA/.ZIP file.")
                        st.stop()
                    md_t = (s_meta.name, s_meta.getvalue())
                    seq_t = [(f.name, f.getvalue()) for f in s_files]
                    ast_t = (s_ast.name, s_ast.getvalue()) if s_ast else None

                jid = bp.start_sequence_job(md_t, seq_t, ast_tuple=ast_t, params={"primer_f": p_f, "primer_r": p_r, "run_picrust2": run_pic})
                pbar = st.progress(0, text="Starting QIIME 2 pipeline...")
                log_box = st.empty()
                while True:
                    with bp.JOBS_LOCK:
                        job = dict(bp.JOBS[jid])
                    pbar.progress(int(job["step_pct"]), text=job["current_step"])
                    log_box.code("\n".join(job["logs"][-35:]))
                    if job["state"] == "done":
                        render_outputs(job["fig_res"], job["csv_summaries"])
                        break
                    if job["state"] == "error":
                        st.error(job["error"])
                        break
                    time.sleep(1.5)

with tab_csv:
    c_l, c_r = st.columns([1, 2.2])
    with c_l:
        f_meta = st.file_uploader("Sample Metadata (CSV/TSV)", type=["csv", "tsv", "txt"])
        f_asv  = st.file_uploader("16S ASV / Feature Table", type=["csv", "tsv", "txt", "gz"])
        f_tax  = st.file_uploader("16S Taxonomy Table (optional)", type=["csv", "tsv", "txt", "gz"])
        f_pwy  = st.file_uploader("PICRUSt2 Pathways (TSV/CSV/.gz)", type=["csv", "tsv", "txt", "gz"])
        f_ko   = st.file_uploader("PICRUSt2 KOs (TSV/CSV/.gz)", type=["csv", "tsv", "txt", "gz"])
        f_ast  = st.file_uploader("Isolate AST Profiles (CSV/TSV)", type=["csv", "tsv", "txt"])
        dpi = st.selectbox("Export Resolution (DPI)", [300, 600], index=0)
        cb1, cb2 = st.columns(2)
        run_up = cb1.button("Generate Figures", type="primary", use_container_width=True)
        run_dm = cb2.button("Load CSV Demo", use_container_width=True)

    with c_r:
        fdict = {}
        if run_dm:
            fdict = {
                "metadata": ("sample_metadata.csv", open(os.path.join(SAMPLE_DIR, "sample_metadata.csv"), "rb").read()),
                "asv_table": ("asv_counts_with_taxonomy.csv", open(os.path.join(SAMPLE_DIR, "asv_counts_with_taxonomy.csv"), "rb").read()),
                "picrust_pathways": ("picrust2_pathways.tsv.gz", open(os.path.join(SAMPLE_DIR, "picrust2_pathways.tsv.gz"), "rb").read()),
                "picrust_ko": ("picrust2_ko.tsv.gz", open(os.path.join(SAMPLE_DIR, "picrust2_ko.tsv.gz"), "rb").read()),
                "ast_table": ("isolate_ast_profiles.csv", open(os.path.join(SAMPLE_DIR, "isolate_ast_profiles.csv"), "rb").read()),
            }
        elif run_up:
            if f_meta: fdict["metadata"] = (f_meta.name, f_meta.getvalue())
            if f_asv:  fdict["asv_table"] = (f_asv.name, f_asv.getvalue())
            if f_tax:  fdict["taxonomy"] = (f_tax.name, f_tax.getvalue())
            if f_pwy:  fdict["picrust_pathways"] = (f_pwy.name, f_pwy.getvalue())
            if f_ko:   fdict["picrust_ko"] = (f_ko.name, f_ko.getvalue())
            if f_ast:  fdict["ast_table"] = (f_ast.name, f_ast.getvalue())

        if fdict:
            with st.spinner("Rendering publication figures..."):
                res = fe.run_full_pipeline(fdict, options={"dpi": dpi})
            render_outputs(res)
