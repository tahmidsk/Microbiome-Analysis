#!/usr/bin/env python3
"""
Automated Raw Sequence (FASTQ / FASTA) -> Trimming -> QIIME 2 -> SILVA 138 -> PICRUSt2
-> Publication CSV Result Tables + 300/600-DPI PNG/PDF Figures Engine.
"""

import io
import os
import re
import uuid
import gzip
import time
import shutil
import zipfile
import tarfile
import tempfile
import threading
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from scipy.spatial.distance import pdist, squareform

import figure_engine as fe
import cloud_seq_engine as cse

APP_DIR = os.path.dirname(os.path.abspath(__file__))

HOME_DIR = os.path.expanduser("~")
DEFAULT_QIIME_BIN = os.environ.get("QIIME2_BIN_DIR", os.path.join(HOME_DIR, "miniconda3", "envs", "amplicon", "bin"))
DEFAULT_PICRUST_BIN = os.environ.get("PICRUST2_BIN_DIR", os.path.join(HOME_DIR, "miniconda3", "envs", "picrust2", "bin"))
CANDIDATE_CLASSIFIERS = [
    os.environ.get("SILVA_CLASSIFIER_QZA", ""),
    os.path.join(APP_DIR, "classifiers", "silva-138-99-nb-classifier.qza"),
    os.path.join(HOME_DIR, "silva-138-99-nb-classifier.qza"),
    os.path.join(HOME_DIR, "1meta", "1IJM_Meta", "env_trim23_28", "silva-138-99-nb-classifier.qza"),
]

JOBS = {}
JOBS_LOCK = threading.Lock()


def _find_tool_across_conda(binary_name, preferred_bin_dir):
    pref = os.path.join(preferred_bin_dir, binary_name)
    if os.path.isfile(pref):
        return pref
    in_path = shutil.which(binary_name)
    if in_path:
        return in_path
    for conda_root in ("miniconda3", "anaconda3", "miniforge3", "mambaforge"):
        envs_dir = os.path.join(HOME_DIR, conda_root, "envs")
        if os.path.isdir(envs_dir):
            for env_name in sorted(os.listdir(envs_dir)):
                cand = os.path.join(envs_dir, env_name, "bin", binary_name)
                if os.path.isfile(cand):
                    return cand
    return ""


def get_capabilities():
    qiime_exe = _find_tool_across_conda("qiime", DEFAULT_QIIME_BIN)
    cutadapt_bin_hint = os.path.dirname(qiime_exe) if qiime_exe else DEFAULT_QIIME_BIN
    cutadapt_exe = _find_tool_across_conda("cutadapt", cutadapt_bin_hint)
    picrust_exe = _find_tool_across_conda("picrust2_pipeline.py", DEFAULT_PICRUST_BIN)
    clf_path = next((p for p in CANDIDATE_CLASSIFIERS if p and os.path.isfile(p)), "")
    has_cloud_db = os.path.isfile(cse.CLOUD_DB_PATH)
    return {
        "has_qiime2": bool(qiime_exe),
        "qiime_exe": qiime_exe,
        "cutadapt_exe": cutadapt_exe,
        "has_picrust2": bool(picrust_exe),
        "picrust_exe": picrust_exe,
        "has_silva_classifier": bool(clf_path),
        "classifier_path": clf_path,
        "has_cloud_engine": has_cloud_db,
    }


def cliffs_delta(x, y):
    x = np.asarray(x); y = np.asarray(y)
    if len(x) == 0 or len(y) == 0:
        return 0.0
    gt = sum(1 for a in x for b in y if a > b)
    lt = sum(1 for a in x for b in y if a < b)
    return (gt - lt) / float(len(x) * len(y))


def compute_comprehensive_csv_tables(md, schema, raw_asv_df, tax_df, stats_df=None, pwy_df=None, ko_df=None, nsti_df=None, ast_df=None, min_prev=2):
    """
    Generate publication-ready CSV tables (Tables 01..12) from processed QIIME 2 / PICRUSt2 outputs.
    Returns dict of {filename: dataframe}.
    """
    csv_tables = {}
    id_col = schema["id_col"]
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    md_idx = md.set_index(id_col).copy()
    md_idx.index = md_idx.index.astype(str)

    # Align raw ASV table and taxonomy
    raw_asv_df.columns = raw_asv_df.columns.astype(str)
    common = [s for s in md_idx.index if s in raw_asv_df.columns]
    counts_all = raw_asv_df[common].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    t_col = next((c for c in tax_df.columns if c.lower() in ("taxon", "taxonomy", "lineage")), tax_df.columns[0])
    tax_ser = tax_df[t_col].reindex(counts_all.index).fillna("Unassigned").astype(str)
    parsed_all = pd.DataFrame([fe.parse_lineage(t) for t in tax_ser], index=counts_all.index)

    # Filter non-bacterial sequences
    is_contam = (
        tax_ser.str.contains("Chloroplast|Mitochondria|Archaea|Eukaryota", case=False, na=False)
        | (parsed_all["Kingdom"] == "Unassigned")
    )
    if (~is_contam).sum() >= 3:
        bact_counts = counts_all.loc[~is_contam].copy()
        bact_tax_ser = tax_ser.loc[~is_contam].copy()
        bact_parsed = parsed_all.loc[~is_contam].copy()
    else:
        bact_counts = counts_all.copy()
        bact_tax_ser = tax_ser.copy()
        bact_parsed = parsed_all.copy()

    # Prevalence filtering
    prev_mask = (bact_counts > 0).sum(axis=1) >= min_prev
    prev_counts = bact_counts.loc[prev_mask].copy() if prev_mask.sum() >= 3 else bact_counts.copy()
    prev_parsed = bact_parsed.loc[prev_counts.index].copy()

    # Table 01: Sample Metadata, Read Tracking & Weighted NSTI
    t1 = md_idx.loc[common].copy()
    if stats_df is not None:
        stats_df.index = stats_df.index.astype(str)
        for col in stats_df.columns:
            t1[f"DADA2_{col}"] = stats_df[col].reindex(common)
    t1["Clean_Bacterial_Reads"] = bact_counts.sum(axis=0).astype(int)
    t1["Clean_Bacterial_ASVs"] = (bact_counts > 0).sum(axis=0).astype(int)
    t1["PrevFiltered_Reads"] = prev_counts.sum(axis=0).astype(int)
    t1["PrevFiltered_ASVs"] = (prev_counts > 0).sum(axis=0).astype(int)
    if nsti_df is not None and "metadata_NSTI" in nsti_df.columns:
        common_asvs = bact_counts.index.intersection(nsti_df.index)
        if len(common_asvs) > 0:
            nsti_vals = pd.to_numeric(nsti_df.loc[common_asvs, "metadata_NSTI"], errors="coerce").fillna(0.0)
            rel_w = bact_counts.loc[common_asvs].div(bact_counts.loc[common_asvs].sum(axis=0).replace(0, 1), axis=1)
            t1["Weighted_NSTI"] = (rel_w.mul(nsti_vals, axis=0)).sum(axis=0).round(4)
    csv_tables["Table_01_Sample_Metadata_and_Read_Tracking.csv"] = t1.reset_index()

    # Table 02: Clean Bacterial ASV Counts with Taxonomy
    t2 = bact_counts.copy()
    t2.insert(0, "Taxon", bact_tax_ser)
    t2.insert(1, "Phylum", bact_parsed["Phylum"])
    t2.insert(2, "Genus", bact_parsed["Genus"])
    t2.index.name = "Feature_ID"
    csv_tables["Table_02_Clean_Bacterial_ASV_Counts_with_Taxonomy.csv"] = t2.reset_index()

    # Table 03: Per-Sample Alpha Diversity (rarefied to min depth >= 100 or unrarefied if shallow)
    min_depth = int(prev_counts.sum(axis=0).min())
    rng = np.random.default_rng(42)
    alpha_rows = []
    for sid in common:
        vec = prev_counts[sid].values.astype(int)
        tot = vec.sum()
        if min_depth >= 50 and tot > min_depth:
            pool = np.repeat(np.arange(len(vec)), vec)
            sub = rng.choice(pool, size=min_depth, replace=False)
            cnt = np.bincount(sub, minlength=len(vec))
        else:
            cnt = vec
        pos = cnt[cnt > 0]
        obs = len(pos)
        f1 = np.sum(pos == 1)
        f2 = np.sum(pos == 2)
        chao1 = obs + (f1 * (f1 - 1)) / (2.0 * (f2 + 1))
        if pos.sum() > 0:
            p = pos / float(pos.sum())
            shannon = float(-np.sum(p * np.log(p)))
            simpson = float(1.0 - np.sum(p ** 2))
            inv_simp = float(1.0 / np.sum(p ** 2))
            pielou = float(shannon / np.log(obs)) if obs > 1 else 0.0
        else:
            shannon = simpson = inv_simp = pielou = 0.0
        row_a = {id_col: sid}
        if season_col: row_a[season_col] = md_idx.loc[sid, season_col]
        if habitat_col: row_a[habitat_col] = md_idx.loc[sid, habitat_col]
        row_a.update({
            "Rarefaction_Depth": min_depth if min_depth >= 50 else int(tot),
            "Observed_ASVs": obs,
            "Chao1": round(chao1, 2),
            "Shannon": round(shannon, 4),
            "Simpson": round(simpson, 4),
            "Inverse_Simpson": round(inv_simp, 2),
            "Pielou_Evenness": round(pielou, 4),
        })
        alpha_rows.append(row_a)
    df_alpha = pd.DataFrame(alpha_rows)
    csv_tables["Table_03_Alpha_Diversity_Per_Sample.csv"] = df_alpha

    # Table 04: Alpha Diversity Group Wilcoxon Statistics
    a_stats = []
    for factor in [c for c in [season_col, habitat_col] if c and df_alpha[c].nunique() >= 2]:
        gvals = sorted(df_alpha[factor].astype(str).unique())
        g1, g2 = gvals[0], gvals[1]
        sub1 = df_alpha[df_alpha[factor].astype(str) == g1]
        sub2 = df_alpha[df_alpha[factor].astype(str) == g2]
        if len(sub1) >= 2 and len(sub2) >= 2:
            for mcol in ["Observed_ASVs", "Chao1", "Shannon", "Simpson", "Inverse_Simpson", "Pielou_Evenness"]:
                v1, v2 = sub1[mcol].values, sub2[mcol].values
                pv = mannwhitneyu(v1, v2, alternative="two-sided").pvalue
                a_stats.append({
                    "Comparison": f"{factor}: {g1} vs {g2}",
                    "Metric": mcol,
                    "Group1": g1, "n1": len(v1), "Mean1": round(float(np.mean(v1)), 3), "SD1": round(float(np.std(v1, ddof=1)), 3),
                    "Group2": g2, "n2": len(v2), "Mean2": round(float(np.mean(v2)), 3), "SD2": round(float(np.std(v2, ddof=1)), 3),
                    "Wilcoxon_P": round(float(pv), 6),
                    "Cliffs_Delta": round(cliffs_delta(v1, v2), 4),
                })
    if a_stats:
        csv_tables["Table_04_Alpha_Diversity_Group_Stats.csv"] = pd.DataFrame(a_stats)

    # Table 05: Beta Diversity PERMANOVA Statistics (Overall + Stratified)
    b_stats = []
    md_sub = md_idx.loc[common]
    for factor in [c for c in [season_col, habitat_col] if c and md_sub[c].nunique() >= 2]:
        _, _, _, perm = fe.pcoa_and_permanova(prev_counts.T, md_sub[factor].astype(str).values)
        b_stats.append({"Subset": "All Samples", "N": len(common), "Metric": "Bray-Curtis", "Factor": factor,
                        "R2_Pct": round(perm["R2"] * 100, 2), "Pseudo_F": round(perm["F"], 3), "P_value": round(perm["P"], 4)})
    if season_col and habitat_col and md_sub[habitat_col].nunique() >= 2:
        for hval in sorted(md_sub[habitat_col].astype(str).unique()):
            sids = md_sub.index[md_sub[habitat_col].astype(str) == hval].tolist()
            if len(sids) >= 4 and md_sub.loc[sids, season_col].nunique() >= 2:
                _, _, _, perm = fe.pcoa_and_permanova(prev_counts[sids].T, md_sub.loc[sids, season_col].astype(str).values)
                b_stats.append({"Subset": hval, "N": len(sids), "Metric": "Bray-Curtis", "Factor": season_col,
                                "R2_Pct": round(perm["R2"] * 100, 2), "Pseudo_F": round(perm["F"], 3), "P_value": round(perm["P"], 4)})
    if b_stats:
        csv_tables["Table_05_Beta_Diversity_PERMANOVA_Stats.csv"] = pd.DataFrame(b_stats)

    # Table 06: Taxonomic Relative Abundance Summary (Phylum, Class, Family, Genus)
    rel = prev_counts.div(prev_counts.sum(axis=0).replace(0, 1), axis=1) * 100.0
    tax_summary_rows = []
    for rank, top_k in [("Phylum", 12), ("Class", 10), ("Family", 15), ("Genus", 20)]:
        rk_mat = rel.groupby(prev_parsed[rank]).sum()
        for tname in rk_mat.mean(axis=1).sort_values(ascending=False).head(top_k).index:
            vec = rk_mat.loc[tname]
            row_t = {"Rank": rank, "Taxon": tname, "Overall_Mean_Pct": round(float(vec.mean()), 3), "Overall_SD_Pct": round(float(vec.std(ddof=1)), 3)}
            if season_col:
                for sv in sorted(md_sub[season_col].astype(str).unique()):
                    sids = md_sub.index[md_sub[season_col].astype(str) == sv]
                    row_t[f"{sv}_Mean_Pct"] = round(float(vec.loc[sids].mean()), 3)
            if habitat_col:
                for hv in sorted(md_sub[habitat_col].astype(str).unique()):
                    sids = md_sub.index[md_sub[habitat_col].astype(str) == hv]
                    row_t[f"{hv}_Mean_Pct"] = round(float(vec.loc[sids].mean()), 3)
            tax_summary_rows.append(row_t)
    csv_tables["Table_06_Taxonomic_Relative_Abundance_Summary.csv"] = pd.DataFrame(tax_summary_rows)

    return csv_tables, bact_counts, bact_tax_ser


# ==============================================================================
# SEQUENCE PARSING & STAGING
# ==============================================================================
def _clean_sample_stem(fname):
    base = os.path.basename(fname)
    for suf in (".fastq.gz", ".fq.gz", ".fastq", ".fq", ".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"):
        if base.lower().endswith(suf):
            base = base[: -len(suf)]
            break
    # Strip Illumina tail like _S14_L001_R1_001 or _R1_001 or _R1 or _1
    m = re.match(r"^(.+?)(?:_L\d{3})?_(?:R?([12]))(?:_001)?$", base, flags=re.I)
    if m:
        stem, direction = m.group(1), m.group(2)
        # Also test if _S\d+ suffix was added by Illumina bcl2fastq, keep both raw stem and stem without _S\d+
        return stem, ("R1" if direction == "1" else "R2")
    return base, "SINGLE"


def stage_uploaded_sequences(seq_files_list, md_sample_ids, work_dir):
    """
    Unpacks uploaded FASTQ/FASTA/ZIP/TAR.GZ files into work_dir/raw_seqs and classifies them as:
      - 'paired_fastq': dict {sample_id: (r1_path, r2_path)}
      - 'single_fastq': dict {sample_id: r1_path}
      - 'demux_fasta':  path to QIIME1DemuxFormat multiplexed .fna (>SampleID_1)
      - 'rep_fasta':    path to unmultiplexed representative .fasta
    """
    raw_dir = os.path.join(work_dir, "raw_seqs")
    os.makedirs(raw_dir, exist_ok=True)

    extracted_paths = []
    for fname, raw_bytes in seq_files_list:
        fl = fname.lower()
        if fl.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
                for member in zf.infolist():
                    if member.is_dir() or os.path.basename(member.filename).startswith("."):
                        continue
                    dest = os.path.join(raw_dir, os.path.basename(member.filename))
                    with open(dest, "wb") as out_f:
                        out_f.write(zf.read(member.filename))
                    extracted_paths.append(dest)
        elif fl.endswith((".tar.gz", ".tgz")):
            with tarfile.open(fileobj=io.BytesIO(raw_bytes), mode="r:gz") as tf:
                for member in tf.getmembers():
                    if not member.isfile() or os.path.basename(member.name).startswith("."):
                        continue
                    dest = os.path.join(raw_dir, os.path.basename(member.name))
                    with open(dest, "wb") as out_f:
                        out_f.write(tf.extractfile(member).read())
                    extracted_paths.append(dest)
        else:
            dest = os.path.join(raw_dir, os.path.basename(fname))
            with open(dest, "wb") as out_f:
                out_f.write(raw_bytes)
            extracted_paths.append(dest)

    fastq_files = [p for p in extracted_paths if p.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))]
    fasta_files = [p for p in extracted_paths if p.lower().endswith((".fasta", ".fa", ".fna", ".fasta.gz", ".fna.gz", ".fa.gz"))]

    md_set = {str(s): str(s) for s in md_sample_ids}
    md_nos_map = {re.sub(r"_S\d+$", "", str(s)): str(s) for s in md_sample_ids}

    def match_md_id(stem):
        if stem in md_set:
            return stem
        stem_no_s = re.sub(r"_S\d+$", "", stem)
        if stem_no_s in md_set:
            return stem_no_s
        if stem_no_s in md_nos_map:
            return md_nos_map[stem_no_s]
        for mid in md_sample_ids:
            if str(mid).lower() == stem.lower() or str(mid).lower() == stem_no_s.lower():
                return str(mid)
        return stem

    if fastq_files:
        by_sample = {}
        for p in sorted(fastq_files):
            # Ensure gzipped for QIIME 2 manifest compatibility
            if not p.lower().endswith(".gz"):
                gz_p = p + ".gz"
                with open(p, "rb") as fin, gzip.open(gz_p, "wb") as fout:
                    shutil.copyfileobj(fin, fout)
                p = gz_p
            stem, direction = _clean_sample_stem(p)
            sid = match_md_id(stem)
            by_sample.setdefault(sid, {})[direction] = p

        paired = {s: (d["R1"], d["R2"]) for s, d in by_sample.items() if "R1" in d and "R2" in d}
        if len(paired) >= max(1, len(by_sample) // 2):
            return "paired_fastq", paired
        single = {s: d.get("R1") or d.get("SINGLE") or list(d.values())[0] for s, d in by_sample.items()}
        return "single_fastq", single

    if fasta_files:
        # Read all FASTA records
        demux_path = os.path.join(work_dir, "combined_demux.fna")
        if len(fasta_files) > 1:
            # Per-sample FASTA files -> write QIIME1DemuxFormat (>SampleID_idx)
            seq_idx = 1
            with open(demux_path, "w", encoding="utf-8") as out_f:
                for p in sorted(fasta_files):
                    stem, _ = _clean_sample_stem(p)
                    sid = match_md_id(stem)
                    opener = gzip.open if p.lower().endswith(".gz") else open
                    with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
                        cur_seq = []
                        for ln in fh:
                            ln = ln.strip()
                            if not ln:
                                continue
                            if ln.startswith(">"):
                                if cur_seq:
                                    out_f.write(f">{sid}_{seq_idx}\n{''.join(cur_seq).upper()}\n")
                                    seq_idx += 1
                                    cur_seq = []
                            else:
                                cur_seq.append(ln)
                        if cur_seq:
                            out_f.write(f">{sid}_{seq_idx}\n{''.join(cur_seq).upper()}\n")
                            seq_idx += 1
            return "demux_fasta", demux_path
        else:
            # Single FASTA file: check if headers carry >SampleID_1 format matching metadata
            p = fasta_files[0]
            opener = gzip.open if p.lower().endswith(".gz") else open
            records = []
            with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
                cur_h, cur_s = None, []
                for ln in fh:
                    ln = ln.strip()
                    if not ln:
                        continue
                    if ln.startswith(">"):
                        if cur_h is not None:
                            records.append((cur_h, "".join(cur_s).upper()))
                        cur_h = ln[1:].split()[0]
                        cur_s = []
                    else:
                        cur_s.append(ln)
                if cur_h is not None:
                    records.append((cur_h, "".join(cur_s).upper()))

            # Check how many headers match SampleID_N or SampleID.N or SampleID|N
            matched_records = []
            for h, s in records:
                prefix = re.split(r"[_|.]", h)[0]
                # Try matching longest sample-id prefix
                hit_sid = None
                for mid in sorted([str(x) for x in md_sample_ids], key=len, reverse=True):
                    if h.startswith(mid + "_") or h.startswith(mid + ".") or h.startswith(mid + "|") or h == mid:
                        hit_sid = mid
                        break
                if not hit_sid and prefix in md_set:
                    hit_sid = prefix
                if hit_sid:
                    matched_records.append((hit_sid, s))

            if len(matched_records) >= max(4, int(0.5 * len(records))):
                with open(demux_path, "w", encoding="utf-8") as out_f:
                    for idx_r, (sid, seq) in enumerate(matched_records, 1):
                        out_f.write(f">{sid}_{idx_r}\n{seq}\n")
                return "demux_fasta", demux_path
            else:
                # Plain FASTA: distribute or treat as single-sample / rep-seqs
                plain_p = os.path.join(work_dir, "input_sequences.fasta")
                with open(plain_p, "w", encoding="utf-8") as out_f:
                    for h, s in records:
                        out_f.write(f">{h}\n{s}\n")
                return "rep_fasta", plain_p

    raise ValueError("No valid FASTQ (.fastq/.fq/.gz) or FASTA (.fasta/.fa/.fna/.gz) files were found in the upload.")


# ==============================================================================
# BACKGROUND BIOINFORMATICS RUNNER
# ==============================================================================
def _update_job(job_id, **kwargs):
    with JOBS_LOCK:
        if job_id in JOBS:
            if "append_log" in kwargs:
                JOBS[job_id]["logs"].append(kwargs.pop("append_log"))
            JOBS[job_id].update(kwargs)


def _run_cmd_logged(job_id, cmd, env, cwd, step_label):
    _update_job(job_id, append_log=f"$ {' '.join(cmd)}")
    proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    out_lines = []
    for line in proc.stdout:
        ln = line.rstrip()
        if ln:
            out_lines.append(ln)
            if len(out_lines) <= 40 or len(out_lines) % 5 == 0:
                _update_job(job_id, append_log=f"  {ln}")
    rc = proc.wait()
    if rc != 0:
        tail = "\n".join(out_lines[-15:])
        raise RuntimeError(f"{step_label} failed (exit {rc}):\n{tail}")


def execute_sequence_job(job_id, md_tuple, seq_files_list, ast_tuple=None, params=None):
    params = params or {}
    caps = get_capabilities()
    work_dir = tempfile.mkdtemp(prefix="microbiome_job_")

    try:
        use_native_q2 = bool(caps["has_qiime2"] and caps["has_silva_classifier"] and not params.get("force_cloud_engine"))
        if not use_native_q2 and not caps.get("has_cloud_engine"):
            raise RuntimeError("Neither native QIIME 2 nor cloud_ref_db.json.gz is available on this server.")

        qiime_exe = caps["qiime_exe"]
        qiime_bin_dir = os.path.dirname(qiime_exe) if qiime_exe else ""
        biom_exe = os.path.join(qiime_bin_dir, "biom") if qiime_bin_dir else ""
        cutadapt_exe = caps["cutadapt_exe"]

        env_q2 = os.environ.copy()
        if qiime_bin_dir:
            env_q2["PATH"] = qiime_bin_dir + ":" + env_q2.get("PATH", "")
        env_q2["MPLBACKEND"] = "Agg"

        threads = int(params.get("threads", min(4, os.cpu_count() or 2)))
        primer_f = (params.get("primer_f") or "").strip().upper()
        primer_r = (params.get("primer_r") or "").strip().upper()
        trim_left_f = int(params.get("trim_left_f", 0))
        trim_left_r = int(params.get("trim_left_r", 0))
        trunc_len_f = int(params.get("trunc_len_f", 0))
        trunc_len_r = int(params.get("trunc_len_r", 0))
        otu_id = float(params.get("fasta_identity", 1.0))
        run_picrust = bool(params.get("run_picrust2", False))
        dpi = int(params.get("dpi", 300))
        min_prev = int(params.get("min_prev", 2))

        engine_name = "Native QIIME 2 + SILVA 138" if use_native_q2 else "Cloud 1-GB-Safe 16S Engine (SILVA 138 + PICRUSt2 Reference DB)"
        _update_job(job_id, state="running", step_pct=5, current_step=f"Parsing Sample Metadata & staging sequences ({engine_name})...",
                    append_log=f"[1/6] Engine: {engine_name}")

        md = fe.read_flexible_table(md_tuple[1], md_tuple[0])
        schema = fe.detect_metadata_schema(md)
        if params.get("season_col") and params["season_col"] in md.columns:
            schema["season_col"] = params["season_col"]
        if params.get("habitat_col") and params["habitat_col"] in md.columns:
            schema["habitat_col"] = params["habitat_col"]

        md_ids = md[schema["id_col"]].astype(str).tolist()
        seq_mode, staged = stage_uploaded_sequences(seq_files_list, md_ids, work_dir)
        _update_job(job_id, step_pct=12, append_log=f"Detected sequence input mode: {seq_mode}")

        stats_df = None
        pwy_df = None
        ko_df = None
        nsti_df = None
        exp_dir = os.path.join(work_dir, "exported")
        os.makedirs(exp_dir, exist_ok=True)
        ft_tsv = os.path.join(exp_dir, "feature-table.tsv")

        if not use_native_q2:
            # ==================================================================
            # CLOUD 1-GB-SAFE PURE-PYTHON ENGINE (RUNS ON STREAMLIT CLOUD!)
            # ==================================================================
            _update_job(job_id, step_pct=30, current_step="Running Cloud 16S trimming, filtering, ASV dereplication & SILVA 138 classification...")
            raw_asv_df, tax_df, stats_df, rep_seqs_dict, pwy_df, ko_df, nsti_df = cse.run_cloud_16s_pipeline(
                seq_mode, staged, params, log_cb=lambda m: _update_job(job_id, append_log=m)
            )
            raw_asv_df.to_csv(ft_tsv, sep="\t")
            tax_df.to_csv(os.path.join(exp_dir, "taxonomy.tsv"), sep="\t")
            with open(os.path.join(exp_dir, "dna-sequences.fasta"), "w", encoding="utf-8") as f_out:
                for aid, s in rep_seqs_dict.items():
                    f_out.write(f">{aid}\n{s}\n")
        else:

            # ======================================================================
            # PATH A: PAIRED-END FASTQ -> QIIME 2 IMPORT -> TRIM -> DADA2
            # ======================================================================
            if seq_mode == "paired_fastq":
                manifest_p = os.path.join(work_dir, "manifest_pe.tsv")
                with open(manifest_p, "w", encoding="utf-8") as mf:
                    mf.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
                    for sid, (r1, r2) in staged.items():
                        mf.write(f"{sid}\t{r1}\t{r2}\n")
                _update_job(job_id, step_pct=18, current_step=f"Importing {len(staged)} paired-end FASTQ samples into QIIME 2...")
                demux_qza = os.path.join(work_dir, "demux_pe.qza")
                _run_cmd_logged(job_id, [
                    qiime_exe, "tools", "import",
                    "--type", "SampleData[PairedEndSequencesWithQuality]",
                    "--input-path", manifest_p,
                    "--output-path", demux_qza,
                    "--input-format", "PairedEndFastqManifestPhred33V2"
                ], env_q2, work_dir, "QIIME 2 Paired-End Import")

                if primer_f and primer_r:
                    _update_job(job_id, step_pct=26, current_step="Trimming 5' primers with qiime cutadapt trim-paired...")
                    trimmed_qza = os.path.join(work_dir, "demux_trimmed.qza")
                    _run_cmd_logged(job_id, [
                        qiime_exe, "cutadapt", "trim-paired",
                        "--i-demultiplexed-sequences", demux_qza,
                        "--p-front-f", primer_f,
                        "--p-front-r", primer_r,
                        "--p-cores", str(threads),
                        "--o-trimmed-sequences", trimmed_qza
                    ], env_q2, work_dir, "Cutadapt Primer Trimming")
                    demux_qza = trimmed_qza

                _update_job(job_id, step_pct=38, current_step="Running QIIME 2 DADA2 paired-end denoising & chimera removal...")
                table_qza = os.path.join(work_dir, "table.qza")
                repseqs_qza = os.path.join(work_dir, "rep-seqs.qza")
                dstats_qza = os.path.join(work_dir, "denoising-stats.qza")
                _run_cmd_logged(job_id, [
                    qiime_exe, "dada2", "denoise-paired",
                    "--i-demultiplexed-seqs", demux_qza,
                    "--p-trim-left-f", str(trim_left_f),
                    "--p-trim-left-r", str(trim_left_r),
                    "--p-trunc-len-f", str(trunc_len_f),
                    "--p-trunc-len-r", str(trunc_len_r),
                    "--p-n-threads", str(threads),
                    "--o-table", table_qza,
                    "--o-representative-sequences", repseqs_qza,
                    "--o-denoising-stats", dstats_qza
                ], env_q2, work_dir, "DADA2 Paired-End Denoising")

                dstats_dir = os.path.join(work_dir, "dstats_exp")
                _run_cmd_logged(job_id, [qiime_exe, "tools", "export", "--input-path", dstats_qza, "--output-path", dstats_dir], env_q2, work_dir, "Export DADA2 Stats")
                st_file = os.path.join(dstats_dir, "stats.tsv")
                if os.path.isfile(st_file):
                    lines = [ln for ln in open(st_file, encoding="utf-8") if not ln.startswith("#q2:")]
                    stats_df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0)

            # ======================================================================
            # PATH B: SINGLE-END FASTQ -> QIIME 2 IMPORT -> TRIM -> DADA2
            # ======================================================================
            elif seq_mode == "single_fastq":
                manifest_p = os.path.join(work_dir, "manifest_se.tsv")
                with open(manifest_p, "w", encoding="utf-8") as mf:
                    mf.write("sample-id\tabsolute-filepath\n")
                    for sid, r1 in staged.items():
                        mf.write(f"{sid}\t{r1}\n")
                _update_job(job_id, step_pct=18, current_step=f"Importing {len(staged)} single-end FASTQ samples into QIIME 2...")
                demux_qza = os.path.join(work_dir, "demux_se.qza")
                _run_cmd_logged(job_id, [
                    qiime_exe, "tools", "import",
                    "--type", "SampleData[SequencesWithQuality]",
                    "--input-path", manifest_p,
                    "--output-path", demux_qza,
                    "--input-format", "SingleEndFastqManifestPhred33V2"
                ], env_q2, work_dir, "QIIME 2 Single-End Import")

                if primer_f:
                    _update_job(job_id, step_pct=26, current_step="Trimming 5' primer with qiime cutadapt trim-single...")
                    trimmed_qza = os.path.join(work_dir, "demux_trimmed.qza")
                    _run_cmd_logged(job_id, [
                        qiime_exe, "cutadapt", "trim-single",
                        "--i-demultiplexed-sequences", demux_qza,
                        "--p-front", primer_f,
                        "--p-cores", str(threads),
                        "--o-trimmed-sequences", trimmed_qza
                    ], env_q2, work_dir, "Cutadapt Single-End Trimming")
                    demux_qza = trimmed_qza

                _update_job(job_id, step_pct=38, current_step="Running QIIME 2 DADA2 single-end denoising...")
                table_qza = os.path.join(work_dir, "table.qza")
                repseqs_qza = os.path.join(work_dir, "rep-seqs.qza")
                dstats_qza = os.path.join(work_dir, "denoising-stats.qza")
                _run_cmd_logged(job_id, [
                    qiime_exe, "dada2", "denoise-single",
                    "--i-demultiplexed-seqs", demux_qza,
                    "--p-trim-left", str(trim_left_f),
                    "--p-trunc-len", str(trunc_len_f),
                    "--p-n-threads", str(threads),
                    "--o-table", table_qza,
                    "--o-representative-sequences", repseqs_qza,
                    "--o-denoising-stats", dstats_qza
                ], env_q2, work_dir, "DADA2 Single-End Denoising")

            # ======================================================================
            # PATH C: FASTA -> CUTADAPT PRIMER TRIM -> QIIME 2 VSEARCH DEREPLICATE / OTU
            # ======================================================================
            elif seq_mode == "demux_fasta":
                fna_in = staged
                if (primer_f or trim_left_f > 0) and cutadapt_exe:
                    _update_job(job_id, step_pct=20, current_step="Trimming primers/adapters from FASTA sequences with Cutadapt...")
                    trimmed_fna = os.path.join(work_dir, "trimmed_demux.fna")
                    ca_cmd = [cutadapt_exe, "-j", str(threads)]
                    if primer_f:
                        ca_cmd += ["-g", primer_f]
                    if primer_r:
                        # Reverse-complement of reverse primer at 3' end if full amplicon FASTA
                        rc_map = str.maketrans("ACGTURYKMSWBDHVN", "TGCAAYRMKSWVHDBN")
                        ca_cmd += ["-a", primer_r.translate(rc_map)[::-1]]
                    if trim_left_f > 0:
                        ca_cmd += ["-u", str(trim_left_f)]
                    ca_cmd += ["-m", "100", "-o", trimmed_fna, fna_in]
                    _run_cmd_logged(job_id, ca_cmd, env_q2, work_dir, "Cutadapt FASTA Trimming")
                    fna_in = trimmed_fna

                _update_job(job_id, step_pct=30, current_step="Importing FASTA into QIIME 2 & running VSEARCH dereplication...")
                seqs_qza = os.path.join(work_dir, "seqs.qza")
                _run_cmd_logged(job_id, [
                    qiime_exe, "tools", "import",
                    "--input-path", fna_in,
                    "--output-path", seqs_qza,
                    "--type", "SampleData[Sequences]"
                ], env_q2, work_dir, "QIIME 2 FASTA Import")

                table_qza = os.path.join(work_dir, "table.qza")
                repseqs_qza = os.path.join(work_dir, "rep-seqs.qza")
                _run_cmd_logged(job_id, [
                    qiime_exe, "vsearch", "dereplicate-sequences",
                    "--i-sequences", seqs_qza,
                    "--o-dereplicated-table", table_qza,
                    "--o-dereplicated-sequences", repseqs_qza
                ], env_q2, work_dir, "VSEARCH Dereplication")

                if otu_id < 1.0:
                    _update_job(job_id, step_pct=40, current_step=f"Clustering FASTA features de novo at {otu_id*100:.1f}% identity...")
                    c_table = os.path.join(work_dir, "table_otu.qza")
                    c_seqs = os.path.join(work_dir, "rep-seqs_otu.qza")
                    _run_cmd_logged(job_id, [
                        qiime_exe, "vsearch", "cluster-features-de-novo",
                        "--i-table", table_qza,
                        "--i-sequences", repseqs_qza,
                        "--p-perc-identity", str(otu_id),
                        "--p-threads", str(threads),
                        "--o-clustered-table", c_table,
                        "--o-clustered-sequences", c_seqs
                    ], env_q2, work_dir, "VSEARCH De Novo Clustering")
                    table_qza, repseqs_qza = c_table, c_seqs

            else:
                raise ValueError("Unmultiplexed single FASTA uploaded without sample prefixes (>SampleID_1). Please upload per-sample FASTA/FASTQ files (or a .zip of per-sample FASTA/FASTQ files) or a multiplexed FASTA with >SampleID_1 headers.")

            # ======================================================================
            # STEP 3: TAXONOMIC CLASSIFICATION (SILVA 138.1) & EXPORT
            # ======================================================================
            if not caps["has_silva_classifier"]:
                raise RuntimeError("SILVA 138 classifier (.qza) was not found. Set SILVA_CLASSIFIER_QZA or place silva-138-99-nb-classifier.qza in classifiers/.")

            _update_job(job_id, step_pct=55, current_step="Classifying representative sequences against SILVA 138.1...")
            tax_qza = os.path.join(work_dir, "taxonomy.qza")
            _run_cmd_logged(job_id, [
                qiime_exe, "feature-classifier", "classify-sklearn",
                "--i-classifier", caps["classifier_path"],
                "--i-reads", repseqs_qza,
                "--p-n-jobs", str(threads),
                "--o-classification", tax_qza
            ], env_q2, work_dir, "SILVA 138 Taxonomic Classification")

            _update_job(job_id, step_pct=68, current_step="Exporting QIIME 2 feature table, sequences, and taxonomy...")
            exp_dir = os.path.join(work_dir, "exported")
            _run_cmd_logged(job_id, [qiime_exe, "tools", "export", "--input-path", table_qza, "--output-path", exp_dir], env_q2, work_dir, "Export Feature Table")
            _run_cmd_logged(job_id, [qiime_exe, "tools", "export", "--input-path", repseqs_qza, "--output-path", exp_dir], env_q2, work_dir, "Export Rep Seqs")
            _run_cmd_logged(job_id, [qiime_exe, "tools", "export", "--input-path", tax_qza, "--output-path", exp_dir], env_q2, work_dir, "Export Taxonomy")

            ft_tsv = os.path.join(exp_dir, "feature-table.tsv")
            _run_cmd_logged(job_id, [biom_exe, "convert", "-i", os.path.join(exp_dir, "feature-table.biom"), "-o", ft_tsv, "--to-tsv"], env_q2, work_dir, "BIOM to TSV")

            raw_asv_df = fe.read_flexible_table(open(ft_tsv, "rb").read(), "feature-table.tsv", index_col=0)
            tax_df = fe.read_flexible_table(open(os.path.join(exp_dir, "taxonomy.tsv"), "rb").read(), "taxonomy.tsv", index_col=0)

            # Prepare clean bacterial FASTA & TSV for optional PICRUSt2
            pwy_df = None
            ko_df = None
            nsti_df = None

            if run_picrust:
                if not caps["has_picrust2"]:
                    _update_job(job_id, append_log="WARNING: PICRUSt2 binary not found; skipping PICRUSt2 step.")
                else:
                    _update_job(job_id, step_pct=76, current_step="Running PICRUSt2 functional & resistome inference (KO, EC, MetaCyc)...")
                    _, bact_counts_tmp, _ = compute_comprehensive_csv_tables(md, schema, raw_asv_df, tax_df, min_prev=1)
                    clean_ids = set(bact_counts_tmp.index.astype(str))

                    bact_tsv = os.path.join(work_dir, "feature-table_bacteria.tsv")
                    bact_counts_tmp.to_csv(bact_tsv, sep="\t")

                    bact_fasta = os.path.join(work_dir, "rep-seqs_bacteria.fasta")
                    with open(os.path.join(exp_dir, "dna-sequences.fasta"), "r", encoding="utf-8") as fin, open(bact_fasta, "w", encoding="utf-8") as fout:
                        keep = False
                        for ln in fin:
                            if ln.startswith(">"):
                                fid = ln[1:].strip().split()[0]
                                keep = (fid in clean_ids)
                            if keep:
                                fout.write(ln)

                    pic_out = os.path.join(work_dir, "picrust2_out")
                    env_pic = os.environ.copy()
                    env_pic["PATH"] = os.path.dirname(caps["picrust_exe"]) + ":" + env_pic.get("PATH", "")
                    _run_cmd_logged(job_id, [
                        caps["picrust_exe"],
                        "-s", bact_fasta,
                        "-i", bact_tsv,
                        "-o", pic_out,
                        "-p", str(threads)
                    ], env_pic, work_dir, "PICRUSt2 Pipeline")

                    pwy_p = os.path.join(pic_out, "pathways_out", "path_abun_unstrat.tsv.gz")
                    ko_p = os.path.join(pic_out, "KO_metagenome_out", "pred_metagenome_unstrat.tsv.gz")
                    nsti_p = os.path.join(pic_out, "marker_predicted_and_nsti.tsv.gz")
                    if os.path.isfile(pwy_p):
                        pwy_df = fe.read_flexible_table(open(pwy_p, "rb").read(), "path_abun_unstrat.tsv.gz", index_col=0)
                    if os.path.isfile(ko_p):
                        ko_df = fe.read_flexible_table(open(ko_p, "rb").read(), "pred_metagenome_unstrat.tsv.gz", index_col=0)
                    if os.path.isfile(nsti_p):
                        nsti_df = fe.read_flexible_table(open(nsti_p, "rb").read(), "marker_predicted_and_nsti.tsv.gz", index_col=0)

        # ======================================================================
        # STEP 4: GENERATE ALL CSV TABLES & ALL PUBLICATION FIGURES
        # ======================================================================
        _update_job(job_id, step_pct=90, current_step="Computing statistical CSV tables and rendering 300-DPI PNG + PDF figures...")
        ast_df = fe.read_flexible_table(ast_tuple[1], ast_tuple[0]) if ast_tuple else None
        csv_tables, _, _ = compute_comprehensive_csv_tables(
            md, schema, raw_asv_df, tax_df, stats_df=stats_df,
            pwy_df=pwy_df, ko_df=ko_df, nsti_df=nsti_df, ast_df=ast_df, min_prev=min_prev
        )

        # Invoke figure_engine on the newly produced tables
        fe_files = {
            "metadata": md_tuple,
            "asv_table": ("feature-table.tsv", open(ft_tsv, "rb").read()),
            "taxonomy": ("taxonomy.tsv", open(os.path.join(exp_dir, "taxonomy.tsv"), "rb").read()),
        }
        if pwy_df is not None:
            fe_files["picrust_pathways"] = ("picrust2_pathways.tsv", pwy_df.to_csv(sep="\t").encode("utf-8"))
        if ko_df is not None:
            fe_files["picrust_ko"] = ("picrust2_ko.tsv", ko_df.to_csv(sep="\t").encode("utf-8"))
        if ast_tuple:
            fe_files["ast_table"] = ast_tuple

        fig_res = fe.run_full_pipeline(fe_files, options={
            "dpi": dpi,
            "min_prev": min_prev,
            "top_n_taxa": int(params.get("top_n_taxa", 10)),
            "season_col": schema["season_col"],
            "habitat_col": schema["habitat_col"],
        })

        # Add per-figure stats CSVs into csv_tables as well
        for item in fig_res["figures"]:
            if item["stats_df"] is not None and not item["stats_df"].empty:
                csv_tables[f"{item['filename']}_Stats.csv"] = item["stats_df"]

        # Build Master Complete ZIP Bundle (Figures + PDFs + All CSVs + QIIME 2 Artifacts/Exports)
        zip_buf = io.BytesIO()
        with zipfile.ZipFile(zip_buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for item in fig_res["figures"]:
                fn = item["filename"]
                zf.writestr(f"01_Figures_PNG_{dpi}DPI/{fn}.png", item["png"])
                zf.writestr(f"02_Figures_Vector_PDF/{fn}.pdf", item["pdf"])
            for c_name, c_df in csv_tables.items():
                zf.writestr(f"03_CSV_Results/{c_name}", c_df.to_csv(index=False))
            zf.writestr("04_QIIME2_Exports/feature-table.tsv", open(ft_tsv, "rb").read())
            zf.writestr("04_QIIME2_Exports/taxonomy.tsv", open(os.path.join(exp_dir, "taxonomy.tsv"), "rb").read())
            zf.writestr("04_QIIME2_Exports/dna-sequences.fasta", open(os.path.join(exp_dir, "dna-sequences.fasta"), "rb").read())
            if pwy_df is not None:
                zf.writestr("05_PICRUSt2_Exports/path_abun_unstrat.tsv", pwy_df.to_csv(sep="\t"))
            if ko_df is not None:
                zf.writestr("05_PICRUSt2_Exports/pred_KO_unstrat.tsv", ko_df.to_csv(sep="\t"))

        fig_res["zip_bytes"] = zip_buf.getvalue()
        csv_summaries = [
            {"filename": k, "rows": len(df), "cols": len(df.columns), "csv_bytes": df.to_csv(index=False).encode("utf-8"),
             "preview": df.head(6).fillna("").to_dict(orient="records")}
            for k, df in csv_tables.items()
        ]

        _update_job(
            job_id,
            state="done",
            step_pct=100,
            current_step=f"Complete! Generated {len(csv_summaries)} CSV result tables and {len(fig_res['figures'])} publication figures.",
            append_log=f"[DONE] Pipeline finished successfully: {len(csv_summaries)} CSV tables + {len(fig_res['figures'])} figures ready.",
            fig_res=fig_res,
            csv_summaries=csv_summaries,
        )

    except Exception as e:
        _update_job(
            job_id,
            state="error",
            current_step=f"Error: {e}",
            append_log=f"[ERROR] {e}",
            error=str(e),
        )
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def start_sequence_job(md_tuple, seq_files_list, ast_tuple=None, params=None):
    job_id = uuid.uuid4().hex[:12]
    with JOBS_LOCK:
        JOBS[job_id] = {
            "job_id": job_id,
            "state": "running",
            "step_pct": 1,
            "current_step": "Initializing bioinformatics job...",
            "logs": ["Job created."],
            "created_at": time.time(),
            "fig_res": None,
            "csv_summaries": None,
            "error": None,
        }
    t = threading.Thread(
        target=execute_sequence_job,
        args=(job_id, md_tuple, seq_files_list, ast_tuple, params),
        daemon=True,
    )
    t.start()
    return job_id
