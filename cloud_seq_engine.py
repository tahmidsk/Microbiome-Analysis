#!/usr/bin/env python3
"""
Lightweight, 1-GB-RAM-Safe Pure-Python 16S FASTQ/FASTA Pipeline for Cloud Hosting.
Performs:
  1. IUPAC 5' Primer Trimming + fixed trim_left / trunc_len
  2. Phred33 Expected-Error Quality Filtering (max_ee <= 2.5)
  3. Paired-End Overlap Merging (min_overlap = 12 bp)
  4. Exact ASV Dereplication & Read Tracking
  5. Vectorized 6-mer Cosine Taxonomic Classification against 2,000 SILVA-138.1 Reference Genomes
  6. Optional 16S-Copy-Normalized Functional KO & MetaCyc Pathway Projection (PICRUSt2 Reference DB)
"""

import os
import re
import json
import gzip
import numpy as np
import pandas as pd

APP_DIR = os.path.dirname(os.path.abspath(__file__))
CLOUD_DB_PATH = os.path.join(APP_DIR, "cloud_ref_db.json.gz")

IUPAC_REGEX = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
    "H": "[ACT]", "V": "[ACG]", "N": "[ACGTN]",
}
RC_TABLE = str.maketrans("ACGTURYKMSWBDHVNacgturykmswbdhvn", "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn")
BASE_CODE = np.full(256, -1, dtype=np.int16)
BASE_CODE[ord("A")] = 0
BASE_CODE[ord("C")] = 1
BASE_CODE[ord("G")] = 2
BASE_CODE[ord("T")] = 3

_CACHED_DB = None


def revcomp(seq):
    return seq.translate(RC_TABLE)[::-1]


def compile_primer_regex(primer):
    if not primer:
        return None
    pat = "".join(IUPAC_REGEX.get(ch.upper(), ch) for ch in primer.strip())
    return re.compile(r"^[ACGTN]{0,12}" + pat)


def seq_to_6mer_vec(seq):
    arr = BASE_CODE[np.frombuffer(seq.upper().encode("ascii", errors="ignore"), dtype=np.uint8)]
    arr = arr[arr >= 0]
    if len(arr) < 6:
        return np.zeros(4096, dtype=np.float32)
    codes = (
        (arr[:-5] << 10) | (arr[1:-4] << 8) | (arr[2:-3] << 6) |
        (arr[3:-2] << 4) | (arr[4:-1] << 2) | arr[5:]
    )
    vec = np.bincount(codes, minlength=4096).astype(np.float32)
    norm = np.linalg.norm(vec)
    if norm > 0:
        vec /= norm
    return vec


def load_cloud_db():
    global _CACHED_DB
    if _CACHED_DB is not None:
        return _CACHED_DB
    with gzip.open(CLOUD_DB_PATH, "rt", encoding="utf-8") as gz:
        raw = json.load(gz)
    refs = raw["refs"]
    mat = np.vstack([seq_to_6mer_vec(r["seq"]) for r in refs]).astype(np.float32)
    _CACHED_DB = {
        "kos": raw["kos"],
        "pwys": raw["pwys"],
        "refs": refs,
        "kmer_mat": mat,  # shape (N_ref, 4096), ~32 MB float32
    }
    return _CACHED_DB


def iter_fastq(path):
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            qual = fh.readline().strip()
            if seq and qual:
                yield seq, qual


def filter_and_trim_read(seq, qual, rx_primer=None, trim_left=0, trunc_len=0, max_ee=2.5):
    if rx_primer:
        m = rx_primer.match(seq)
        if m:
            cut = m.end()
            seq = seq[cut:]
            qual = qual[cut:]
    if trim_left > 0:
        seq = seq[trim_left:]
        qual = qual[trim_left:]
    if trunc_len > 0:
        if len(seq) < trunc_len:
            return None, None
        seq = seq[:trunc_len]
        qual = qual[:trunc_len]
    if len(seq) < 90 or "N" in seq:
        return None, None
    q_arr = np.frombuffer(qual.encode("ascii", errors="replace"), dtype=np.uint8).astype(np.int32) - 33
    ee = float(np.sum(10.0 ** (-np.clip(q_arr, 2, 42) / 10.0)))
    if ee > max_ee:
        return None, None
    return seq, qual


def merge_pair(s1, q1, s2, q2, min_overlap=12, max_mismatch_rate=0.12):
    s2_rc = revcomp(s2)
    q2_rc = q2[::-1]
    max_ov = min(len(s1), len(s2_rc))
    for ov in range(max_ov, min_overlap - 1, -1):
        sub1 = s1[-ov:]
        sub2 = s2_rc[:ov]
        if sub1 == sub2:
            return s1 + s2_rc[ov:]
        # Fast mismatch check on anchor
        if sub1[:6] == sub2[:6] or sub1[-6:] == sub2[-6:]:
            mm = sum(1 for a, b in zip(sub1, sub2) if a != b)
            if mm <= int(ov * max_mismatch_rate):
                consensus = [a if ord(qa) >= ord(qb) else b for a, b, qa, qb in zip(sub1, sub2, q1[-ov:], q2_rc[:ov])]
                return s1[:-ov] + "".join(consensus) + s2_rc[ov:]
    return None


def run_cloud_16s_pipeline(seq_mode, staged, params, log_cb=None):
    """
    Pure-Python 1-GB-safe execution returning:
      raw_asv_df, tax_df, stats_df, rep_seqs_dict, pwy_df, ko_df, nsti_df
    """
    def log(msg):
        if log_cb:
            log_cb(msg)

    rx_f = compile_primer_regex(params.get("primer_f", ""))
    rx_r = compile_primer_regex(params.get("primer_r", ""))
    tl_f = int(params.get("trim_left_f", 0))
    tl_r = int(params.get("trim_left_r", 0))
    tr_f = int(params.get("trunc_len_f", 0))
    tr_r = int(params.get("trunc_len_r", 0))
    run_picrust = bool(params.get("run_picrust2", False))

    sample_seq_counts = {}
    stats_rows = []

    if seq_mode == "paired_fastq":
        log(f"[Cloud Engine] Trimming, Phred filtering, and overlap-merging {len(staged)} paired-end FASTQ samples...")
        for sid, (r1_p, r2_p) in staged.items():
            n_in = n_filt = n_merg = 0
            s_counts = {}
            for (s1, q1), (s2, q2) in zip(iter_fastq(r1_p), iter_fastq(r2_p)):
                n_in += 1
                s1t, q1t = filter_and_trim_read(s1, q1, rx_f, tl_f, tr_f)
                if not s1t:
                    continue
                s2t, q2t = filter_and_trim_read(s2, q2, rx_r, tl_r, tr_r)
                if not s2t:
                    continue
                n_filt += 1
                merged = merge_pair(s1t, q1t, s2t, q2t)
                if merged:
                    n_merg += 1
                    s_counts[merged] = s_counts.get(merged, 0) + 1
            sample_seq_counts[sid] = s_counts
            stats_rows.append({"sample-id": sid, "input": n_in, "filtered": n_filt, "merged": n_merg})

    elif seq_mode == "single_fastq":
        log(f"[Cloud Engine] Trimming and Phred quality-filtering {len(staged)} single-end FASTQ samples...")
        for sid, r1_p in staged.items():
            n_in = n_filt = 0
            s_counts = {}
            for s1, q1 in iter_fastq(r1_p):
                n_in += 1
                s1t, _ = filter_and_trim_read(s1, q1, rx_f, tl_f, tr_f)
                if s1t:
                    n_filt += 1
                    s_counts[s1t] = s_counts.get(s1t, 0) + 1
            sample_seq_counts[sid] = s_counts
            stats_rows.append({"sample-id": sid, "input": n_in, "filtered": n_filt, "merged": n_filt})

    elif seq_mode == "demux_fasta":
        log("[Cloud Engine] Trimming and dereplicating multiplexed FASTA sequences...")
        rx_r_rc = compile_primer_regex(revcomp(params.get("primer_r", ""))) if params.get("primer_r") else None
        tot_by_sid = {}
        kept_by_sid = {}
        with open(staged, "r", encoding="utf-8") as fh:
            cur_sid = None
            cur_s = []
            for ln in fh:
                ln = ln.strip()
                if not ln:
                    continue
                if ln.startswith(">"):
                    if cur_sid and cur_s:
                        seq = "".join(cur_s).upper()
                        tot_by_sid[cur_sid] = tot_by_sid.get(cur_sid, 0) + 1
                        if rx_f:
                            m = rx_f.match(seq)
                            if m: seq = seq[m.end():]
                        if tl_f > 0:
                            seq = seq[tl_f:]
                        if tr_f > 0 and len(seq) >= tr_f:
                            seq = seq[:tr_f]
                        if len(seq) >= 90 and seq.count("N") <= 2:
                            d = sample_seq_counts.setdefault(cur_sid, {})
                            d[seq] = d.get(seq, 0) + 1
                            kept_by_sid[cur_sid] = kept_by_sid.get(cur_sid, 0) + 1
                    hdr = ln[1:].split()[0]
                    cur_sid = hdr.rsplit("_", 1)[0]
                    cur_s = []
                else:
                    cur_s.append(ln)
            if cur_sid and cur_s:
                seq = "".join(cur_s).upper()
                tot_by_sid[cur_sid] = tot_by_sid.get(cur_sid, 0) + 1
                if rx_f:
                    m = rx_f.match(seq)
                    if m: seq = seq[m.end():]
                if tl_f > 0:
                    seq = seq[tl_f:]
                if tr_f > 0 and len(seq) >= tr_f:
                    seq = seq[:tr_f]
                if len(seq) >= 90 and seq.count("N") <= 2:
                    d = sample_seq_counts.setdefault(cur_sid, {})
                    d[seq] = d.get(seq, 0) + 1
                    kept_by_sid[cur_sid] = kept_by_sid.get(cur_sid, 0) + 1
        for sid, nin in tot_by_sid.items():
            nk = kept_by_sid.get(sid, 0)
            stats_rows.append({"sample-id": sid, "input": nin, "filtered": nk, "merged": nk})
    else:
        raise ValueError("Unsupported sequence format. Upload paired/single FASTQ or sample-prefixed/per-sample FASTA files.")

    # Build global ASV matrix (drop ultra-rare global singletons if total unique > 50 to remove sequencing errors)
    global_totals = {}
    for sid, sc in sample_seq_counts.items():
        for seq, c in sc.items():
            global_totals[seq] = global_totals.get(seq, 0) + c

    if not global_totals:
        raise ValueError("0 reads passed primer trimming / quality filtering / paired-end overlap merging. Check your primer or truncation settings.")

    sorted_seqs = sorted(global_totals.keys(), key=lambda s: global_totals[s], reverse=True)
    if len(sorted_seqs) > 40:
        kept_seqs = [s for s in sorted_seqs if global_totals[s] >= 2]
        if len(kept_seqs) < 10:
            kept_seqs = sorted_seqs[:500]
    else:
        kept_seqs = sorted_seqs

    kept_seqs = kept_seqs[:4000]  # Memory safeguard for 1-GB cloud container
    sids = sorted(sample_seq_counts.keys())
    asv_ids = [f"ASV_{i:04d}" for i in range(1, len(kept_seqs) + 1)]
    rep_seqs = dict(zip(asv_ids, kept_seqs))

    mat_counts = np.zeros((len(kept_seqs), len(sids)), dtype=int)
    for j, sid in enumerate(sids):
        sc = sample_seq_counts[sid]
        for i, seq in enumerate(kept_seqs):
            mat_counts[i, j] = sc.get(seq, 0)

    raw_asv_df = pd.DataFrame(mat_counts, index=asv_ids, columns=sids)
    raw_asv_df.index.name = "Feature ID"
    stats_df = pd.DataFrame(stats_rows).set_index("sample-id") if stats_rows else None

    # Vectorized 6-mer Cosine Classification against 2,000 SILVA-138.1 Reference Genomes
    log(f"[Cloud Engine] Classifying {len(asv_ids)} ASVs against SILVA 138.1 reference database...")
    db = load_cloud_db()
    q_f = np.vstack([seq_to_6mer_vec(s) for s in kept_seqs]).astype(np.float32)
    q_rc = np.vstack([seq_to_6mer_vec(revcomp(s)) for s in kept_seqs]).astype(np.float32)

    sim_f = q_f @ db["kmer_mat"].T
    sim_rc = q_rc @ db["kmer_mat"].T
    best_f_idx = np.argmax(sim_f, axis=1)
    best_rc_idx = np.argmax(sim_rc, axis=1)
    best_f_val = sim_f[np.arange(len(asv_ids)), best_f_idx]
    best_rc_val = sim_rc[np.arange(len(asv_ids)), best_rc_idx]

    use_rc = best_rc_val > best_f_val
    best_idx = np.where(use_rc, best_rc_idx, best_f_idx)
    best_sim = np.where(use_rc, best_rc_val, best_f_val)

    tax_rows = []
    nsti_rows = []
    for i, aid in enumerate(asv_ids):
        sim = float(best_sim[i])
        ref_entry = db["refs"][int(best_idx[i])]
        lineage = ref_entry["tax"] if sim >= 0.42 else "Unassigned"
        tax_rows.append({"Feature ID": aid, "Taxon": lineage, "Confidence": round(sim, 4)})
        nsti_rows.append({"sequence": aid, "metadata_NSTI": round(max(0.01, 1.0 - sim), 4)})

    tax_df = pd.DataFrame(tax_rows).set_index("Feature ID")
    nsti_df = pd.DataFrame(nsti_rows).set_index("sequence")

    pwy_df = None
    ko_df = None
    if run_picrust:
        log("[Cloud Engine] Projecting 16S-copy-normalized KEGG Orthologs & MetaCyc pathways...")
        ko_names = db["kos"]
        pwy_names = db["pwys"]
        ko_mat = np.zeros((len(ko_names), len(sids)), dtype=np.float64)
        pwy_mat = np.zeros((len(pwy_names), len(sids)), dtype=np.float64)
        ko_pos = {k: idx for idx, k in enumerate(ko_names)}
        pwy_pos = {p: idx for idx, p in enumerate(pwy_names)}

        for i, aid in enumerate(asv_ids):
            if tax_df.loc[aid, "Taxon"] == "Unassigned":
                continue
            ref_entry = db["refs"][int(best_idx[i])]
            norm_counts = mat_counts[i, :] / float(max(1, ref_entry["c16"]))
            for k, copy_n in ref_entry["ko"].items():
                ko_mat[ko_pos[k], :] += norm_counts * copy_n
            for p, score in ref_entry["pwy"].items():
                pwy_mat[pwy_pos[p], :] += norm_counts * score

        ko_df = pd.DataFrame(np.round(ko_mat, 2), index=[f"ko:{k}" for k in ko_names], columns=sids)
        ko_df.index.name = "function"
        pwy_df = pd.DataFrame(np.round(pwy_mat, 2), index=pwy_names, columns=sids)
        pwy_df.index.name = "pathway"

    return raw_asv_df, tax_df, stats_df, rep_seqs, pwy_df, ko_df, nsti_df
