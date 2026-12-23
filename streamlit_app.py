#!/usr/bin/env python3
"""
Streamlit Entrypoint for Microbiome, QIIME 2, PICRUSt2 & AMR Publication Studio.
Works BOTH:
  - Locally (uses Native Conda QIIME 2 + SILVA 138 + PICRUSt2 when detected)
  - Online on 1-GB Streamlit Community Cloud (automatically uses the built-in 1-GB-safe
    Cloud 16S Engine with SILVA 138.1 + PICRUSt2 Reference Database!)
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
    "1. Raw FASTQ / FASTA -> 16S Trimming, Taxonomy & Functional Profiling -> CSVs & Figures",
    "2. Preprocessed CSV / TSV Tables -> Instant Figures"
])


def render_outputs(res, csv_summaries=None):
    for w in res["warnings"]:
        st.warning(w)
    if res["figures"]:
        st.success(f"Generated {len(res['figures'])} publication figures" + (f" and {len(csv_summaries)} CSV result tables!" if csv_summaries else "!"))
        st.download_button(
            "Download Complete Bundle: Figures (PNG + Vector PDF) + All CSV Results (.ZIP)",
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
                        key=f"csv_{i}_{item['filename']}_{time.time()}"
                    )
        for fig in res["figures"]:
            st.subheader(fig["title"])
            st.image(fig["png"], use_container_width=True)
            c1, c2, _ = st.columns([1, 1, 4])
            c1.download_button("Download PNG", data=fig["png"], file_name=f"{fig['filename']}.png", mime="image/png", key=f"s_png_{fig['id']}_{time.time()}")
            c2.download_button("Download Vector PDF", data=fig["pdf"], file_name=f"{fig['filename']}.pdf", mime="application/pdf", key=f"s_pdf_{fig['id']}_{time.time()}")
            if fig["stats_df"] is not None and not fig["stats_df"].empty:
                with st.expander("View Underlying Summary Statistics"):
                    st.dataframe(fig["stats_df"], use_container_width=True)
            st.divider()


with tab_seq:
    if caps["has_qiime2"] and caps["has_silva_classifier"]:
        st.caption("Backend active: **Native QIIME 2 + SILVA 138.1**" + (" **+ PICRUSt2**" if caps["has_picrust2"] else ""))
    else:
        st.caption("Backend active: **Cloud 1-GB-Safe 16S Engine** (Primer trimming, Phred filtering, paired-end merging, exact ASV table, SILVA 138.1 reference classification & PICRUSt2 reference KO/MetaCyc projection)")

    c_left, c_right = st.columns([1, 2.1])
    with c_left:
        st.subheader("1. Upload Sequences & Metadata")
        s_meta = st.file_uploader("Sample Metadata (CSV/TSV)", type=["csv", "tsv", "txt"], key="seq_md")
        s_files = st.file_uploader(
            "Raw FASTQ / FASTA / .ZIP Files",
            type=["fastq", "fq", "fasta", "fa", "fna", "gz", "zip", "tgz"],
            accept_multiple_files=True,
            help="Upload paired-end or single-end FASTQ (.fastq/.gz), per-sample FASTA, multiplexed FASTA (>SampleID_1), or a .zip archive."
        )
        s_ast = st.file_uploader("Isolate AST CSV (Optional — adds Fig 6a & Fig 7)", type=["csv", "tsv"], key="seq_ast")

        st.subheader("2. Trimming & Pipeline Options")
        use_v3v4 = st.checkbox("Trim standard V3–V4 5' primers (341F / 805R)", value=False)
        p_f = st.text_input("Forward 5' Primer", value="CCTACGGGNGGCWGCAG" if use_v3v4 else "")
        p_r = st.text_input("Reverse 5' Primer", value="GACTACHVGGGTATCTAATCC" if use_v3v4 else "")
        tcol1, tcol2 = st.columns(2)
        tl_f = tcol1.number_input("Trim Left F (bp)", min_value=0, max_value=60, value=0)
        tl_r = tcol2.number_input("Trim Left R (bp)", min_value=0, max_value=60, value=0)
        tr_f = tcol1.number_input("Trunc Len F (0=off)", min_value=0, max_value=300, value=0)
        tr_r = tcol2.number_input("Trunc Len R (0=off)", min_value=0, max_value=300, value=0)
        seq_dpi = st.selectbox("Figure Resolution (DPI)", [300, 600], index=0, key="seq_dpi")
        run_pic = st.checkbox("Run Functional & Resistome Prediction (KO + MetaCyc -> Figs 5 & 6)", value=True)

        b1, b2 = st.columns(2)
        start_seq = b1.button("Run Pipeline", type="primary", use_container_width=True)
        demo_seq  = b2.button("Run FASTA Demo", use_container_width=True)

    with c_right:
        if start_seq or demo_seq:
            if demo_seq:
                md_t = ("demo_seq_metadata.csv", open(os.path.join(SAMPLE_DIR, "demo_seq_metadata.csv"), "rb").read())
                seq_t = [("demo_16s_sequences.fasta", open(os.path.join(SAMPLE_DIR, "demo_16s_sequences.fasta"), "rb").read())]
                ast_t = ("isolate_ast_profiles.csv", open(os.path.join(SAMPLE_DIR, "isolate_ast_profiles.csv"), "rb").read())
            else:
                if not s_meta or not s_files:
                    st.error("Please upload both Sample Metadata (CSV/TSV) and at least one FASTQ/FASTA/.ZIP sequence file.")
                    st.stop()
                md_t = (s_meta.name, s_meta.getvalue())
                seq_t = [(f.name, f.getvalue()) for f in s_files]
                ast_t = (s_ast.name, s_ast.getvalue()) if s_ast else None

            params = {
                "primer_f": p_f, "primer_r": p_r,
                "trim_left_f": tl_f, "trim_left_r": tl_r,
                "trunc_len_f": tr_f, "trunc_len_r": tr_r,
                "run_picrust2": run_pic, "dpi": seq_dpi,
            }
            jid = bp.start_sequence_job(md_t, seq_t, ast_tuple=ast_t, params=params)
            pbar = st.progress(0, text="Starting 16S pipeline...")
            log_box = st.empty()
            while True:
                with bp.JOBS_LOCK:
                    job = dict(bp.JOBS[jid])
                pbar.progress(int(job["step_pct"]), text=job["current_step"])
                log_box.code("\n".join(job["logs"][-30:]))
                if job["state"] == "done":
                    render_outputs(job["fig_res"], job["csv_summaries"])
                    break
                if job["state"] == "error":
                    st.error(job["error"])
                    break
                time.sleep(1.0)
        else:
            st.info("Upload your raw **FASTQ / FASTA** files + **Sample Metadata CSV** on the left (or click **Run FASTA Demo**) to automatically trim reads, build the ASV table, classify against SILVA 138.1, infer functional/resistome profiles, and generate all CSV result tables + 300-DPI figures.")


with tab_csv:
    c_l, c_r = st.columns([1, 2.1])
    with c_l:
        st.subheader("Upload Preprocessed CSV / TSV Tables")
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
        else:
            st.info("Upload any combination of preprocessed CSV/TSV tables on the left or click **Load CSV Demo** to immediately render publication PNG + Vector PDF figures.")
