# Microbiome, QIIME 2, PICRUSt2 & AMR Publication Studio

End-to-end web application supporting **two workflows**:
1. **Mode 1 — Raw FASTQ / FASTA Bioinformatics Pipeline**: Upload paired-end or single-end `.fastq` / `.fastq.gz`, per-sample `.fasta` / `.fna`, multiplexed `.fasta`, or a `.zip` / `.tar.gz` folder of sequences alongside Sample Metadata (and optional Isolate AST CSV). Automatically runs:
   - **5' Primer Trimming** (`qiime cutadapt` / `cutadapt`)
   - **QIIME 2 Denoising / Dereplication** (`qiime dada2 denoise-paired` / `denoise-single` for FASTQ; `qiime vsearch dereplicate-sequences` + optional OTU clustering for FASTA)
   - **SILVA 138.1 Taxonomic Classification** (`qiime feature-classifier classify-sklearn`) + non-bacterial contaminant filtering
   - **Optional PICRUSt2 Functional & Resistome Inference** (`picrust2_pipeline.py` for KEGG Orthologs, EC numbers, MetaCyc pathways, and weighted NSTI)
   - **Automated Statistical CSV Tables** (`Table_01`–`Table_06` + per-figure statistical CSVs)
   - **7 Publication-Grade Figures** (`300/600-DPI PNG` + `Vector PDF`) packaged in a single `.ZIP` bundle.
2. **Mode 2 — Preprocessed CSV / TSV Tables to Instant Figures**: Upload existing metadata, ASV/taxonomy, PICRUSt2, and/or isolate AST tables to generate publication figures in seconds.

## Quick Start (Local Workstation / Linux Server)

```bash
./start_webapp.sh
```

Open **http://localhost:8550** in your browser.
- Click **"Run FASTA -> QIIME 2 Demo"** at the top right to execute a live QIIME 2 + VSEARCH + SILVA 138 run on the bundled synthetic 16S dataset.
- Click **"Instant CSV Figures Demo"** to immediately render all 7 figures from the synthetic CSV/TSV templates.

### Environment Variables (Optional Overrides)
- `QIIME2_BIN_DIR`: Path to Conda `bin/` containing `qiime` and `cutadapt` (defaults to `~/miniconda3/envs/amplicon/bin`).
- `PICRUST2_BIN_DIR`: Path to Conda `bin/` containing `picrust2_pipeline.py` (defaults to `~/miniconda3/envs/picrust2/bin`).
- `SILVA_CLASSIFIER_QZA`: Path to `silva-138-99-nb-classifier.qza` (auto-detected in `classifiers/` or home directory).

## Free Online Hosting (Streamlit Community Cloud)

`streamlit_app.py` and `requirements.txt` are pre-configured for [https://share.streamlit.io](https://share.streamlit.io):
1. Sign in to [https://share.streamlit.io](https://share.streamlit.io) with GitHub and click **New app**.
2. Select repository **`tahmidsk/Microbiome-Analysis`**, branch **`main`**, and main file path **`streamlit_app.py`**.
3. Click **Deploy** (note: 1-GB cloud containers run Mode 2 CSV-to-Figures online, while full QIIME 2 + SILVA 138 + PICRUSt2 jobs run on workstations/servers with >= 8–16 GB RAM).
