#!/usr/bin/env python3
"""
Publication-Grade Microbiome, PICRUSt2 & AMR Figure Generation Engine.
Accepts standard CSV/TSV(.gz) tables and generates 300-600 DPI PNG + vector PDF figures
alongside statistical summary CSVs.
"""

import io
import os
import re
import json
import gzip
import zipfile
import warnings
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import matplotlib.gridspec as gridspec
import seaborn as sns

from scipy.stats import mannwhitneyu, spearmanr, fisher_exact
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, leaves_list

warnings.filterwarnings("ignore")

APP_DIR = os.path.dirname(os.path.abspath(__file__))
METACYC_JSON = os.path.join(APP_DIR, "metacyc_descriptions.json")
METACYC_DESC = {}
if os.path.exists(METACYC_JSON):
    with open(METACYC_JSON, "r", encoding="utf-8") as fh:
        METACYC_DESC = json.load(fh)

# Global publication rcParams
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "grid.alpha": 0.25,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

PALETTE_SEASON = {"Dry": "#D95F02", "Monsoon": "#1F78B4"}
PALETTE_HABITAT = {"Water": "#2B8CBE", "Sediment": "#8C510A"}
PHYLUM_COLORS = [
    "#1F78B4", "#33A02C", "#E31A1C", "#FF7F00", "#6A3D9A",
    "#A6CEE3", "#B2DF8A", "#FB9A99", "#FDBF6F", "#CAB2D6", "#BDBDBD"
]

ICNP_MAP = {
    "Proteobacteria": "Pseudomonadota (Proteobacteria)",
    "Firmicutes": "Bacillota (Firmicutes)",
    "Chloroflexi": "Chloroflexota (Chloroflexi)",
    "Actinobacteria": "Actinobacteriota",
    "Bacteroidetes": "Bacteroidota",
    "Planctomycetes": "Planctomycetota",
    "Verrucomicrobia": "Verrucomicrobiota",
    "Acidobacteria": "Acidobacteriota",
}

BIOGEO_KOS = [
    ("K10535", "hao (Nitrification)"),
    ("K10944", "amoA/pmoA (Nitrif./C1)"),
    ("K00370", "narG (Denitrification)"),
    ("K00368", "nirK (Denitrification)"),
    ("K00362", "nirB (DNRA)"),
    ("K17222", "soxA (S oxidation)"),
    ("K17226", "soxY (S oxidation)"),
    ("K17227", "soxZ (S oxidation)"),
    ("K00394", "aprA (Sulfate red.)"),
    ("K14028", "mxaF (Methanol ox.)"),
    ("K07787", "cusA (Cu/Ag efflux)"),
    ("K03325", "arsB (Arsenite efflux)"),
]

CURATED_AMR_KOS = [
    ("K03585", "acrA/mexA", "Multidrug Efflux", None),
    ("K18138", "acrB/mexB", "Multidrug Efflux", None),
    ("K03327", "norM/mdtK", "Multidrug Efflux", None),
    ("K07552", "bcr/tcaB", "Multidrug Efflux", None),
    ("K03446", "emrB", "Multidrug Efflux", None),
    ("K03543", "emrA", "Multidrug Efflux", None),
    ("K18139", "oprM/tolC", "Multidrug Efflux", None),
    ("K08153", "blt", "Multidrug Efflux", None),
    ("K18104", "abcA/bmrA", "Multidrug Efflux", None),
    ("K17836", "penP", "Beta-lactamases", "Beta-lactams"),
    ("K17837", "bla_ClassA1", "Beta-lactamases", "Beta-lactams"),
    ("K17838", "bla_ClassA2", "Beta-lactamases", "Beta-lactams"),
    ("K01467", "ampC", "Beta-lactamases", "Beta-lactams"),
    ("K20320", "blaPDC", "Beta-lactamases", "Beta-lactams"),
    ("K18973", "blaOXA-50", "Beta-lactamases", "Beta-lactams"),
    ("K18699", "blaTEM/SHV", "Beta-lactamases", "Beta-lactams"),
    ("K08151", "tetA", "Tetracyclines", "Tetracyclines"),
    ("K18220", "tetM/tetO", "Tetracyclines", "Tetracyclines"),
    ("K08168", "tetB", "Tetracyclines", "Tetracyclines"),
    ("K13888", "macA", "Macrolides", "Macrolides"),
    ("K05685", "macB", "Macrolides", "Macrolides"),
    ("K00662", "aac(3)", "Aminoglycosides", "Aminoglycosides"),
    ("K00663", "aac(6')", "Aminoglycosides", "Aminoglycosides"),
    ("K18815", "aac(6')-Ib", "Aminoglycosides", "Aminoglycosides"),
    ("K18816", "aac(6')-I", "Aminoglycosides", "Aminoglycosides"),
    ("K04343", "aph(3')-I", "Aminoglycosides", "Aminoglycosides"),
    ("K00984", "aadA", "Aminoglycosides", "Aminoglycosides"),
    ("K05593", "aadK", "Aminoglycosides", "Aminoglycosides"),
    ("K18824", "sul2", "Folate Inhibitors", "Folate Inhibitors"),
    ("K18974", "sul1", "Folate Inhibitors", "Folate Inhibitors"),
    ("K00638", "catB", "Phenicols", "Phenicols"),
    ("K19271", "catA", "Phenicols", "Phenicols"),
    ("K18555", "qnr/mcbG", "Fluoroquinolones", "Fluoroquinolones"),
    ("K16907", "fq_ATP", "Fluoroquinolones", "Fluoroquinolones"),
    ("K16905", "fq_perm1", "Fluoroquinolones", "Fluoroquinolones"),
    ("K07667", "kdpE", "Metal/Envelope Stress", None),
    ("K07666", "qseB", "Metal/Envelope Stress", None),
    ("K07665", "cusR/copR", "Metal/Envelope Stress", None),
    ("K01551", "arsA", "Metal/Envelope Stress", None),
]

ANTIBIOTIC_TO_CLASS = {
    "ampicillin": "Beta-lactams",
    "piperacillin/tazobactam": "Beta-lactams",
    "amoxicillin": "Beta-lactams",
    "tetracycline": "Tetracyclines",
    "doxycycline": "Tetracyclines",
    "azithromycin": "Macrolides",
    "erythromycin": "Macrolides",
    "co-trimoxazole": "Folate Inhibitors",
    "trimethoprim/sulfamethoxazole": "Folate Inhibitors",
    "chloramphenicol": "Phenicols",
    "gentamicin": "Aminoglycosides",
    "neomycin": "Aminoglycosides",
    "amikacin": "Aminoglycosides",
    "ciprofloxacin": "Fluoroquinolones",
    "levofloxacin": "Fluoroquinolones",
}


# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================
def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    if len(p) == 0:
        return p
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        adj[order[i]] = val
        prev = val
    return np.clip(adj, 0.0, 1.0)


def read_flexible_table(raw_bytes, filename="table.csv", index_col=None):
    """Read CSV, TSV, BIOM-exported TSV, or .gz into a pandas DataFrame."""
    if filename.lower().endswith(".gz") or raw_bytes[:2] == b"\x1f\x8b":
        text = gzip.decompress(raw_bytes).decode("utf-8", errors="replace")
    else:
        text = raw_bytes.decode("utf-8-sig", errors="replace")

    lines = [ln for ln in text.splitlines() if ln.strip()]
    skip = 0
    if lines and lines[0].startswith("# Constructed from biom"):
        skip = 1
    first_header = lines[skip] if len(lines) > skip else ""
    sep = "\t" if first_header.count("\t") > first_header.count(",") else ","
    df = pd.read_csv(io.StringIO("\n".join(lines[skip:])), sep=sep, index_col=index_col)
    if df.index.name and str(df.index.name).startswith("#"):
        df.index.name = str(df.index.name).lstrip("#").strip()
    df.columns = [str(c).lstrip("#").strip() for c in df.columns]
    return df


def detect_metadata_schema(md):
    cols = list(md.columns)
    id_col = next((c for c in cols if c.lower() in ("sample-id", "sample_id", "sampleid", "id", "library_id", "sample")), cols[0])
    season_col = next((c for c in cols if c.lower() in ("season", "treatment", "period", "condition", "group1")), None)
    habitat_col = next((c for c in cols if c.lower() in ("sampletype", "habitat", "matrix", "environment", "source", "group2")), None)

    cat_cols = [c for c in cols if c != id_col and (md[c].dtype == "object" or md[c].nunique() <= 6)]
    if not season_col and len(cat_cols) >= 1:
        season_col = cat_cols[0]
    if not habitat_col and len(cat_cols) >= 2:
        habitat_col = next((c for c in cat_cols if c != season_col), None)

    label_col = next((c for c in cols if c.lower() in ("figurename", "samplecode", "sample_code", "label")), id_col)

    ignore_num = {id_col.lower(), "station_number", "station", "lat", "latitude", "lon", "longitude", "year", "month", "day"}
    env_cols = []
    for c in cols:
        if c in (id_col, season_col, habitat_col, label_col) or c.lower() in ignore_num:
            continue
        s = pd.to_numeric(md[c], errors="coerce")
        if s.notna().sum() >= max(4, int(0.6 * len(md))) and s.nunique() > 2:
            env_cols.append(c)

    return {
        "id_col": id_col,
        "season_col": season_col,
        "habitat_col": habitat_col,
        "label_col": label_col,
        "env_cols": env_cols,
    }


def parse_lineage(tax_str):
    if not isinstance(tax_str, str) or not tax_str.strip():
        return {"Kingdom": "Unassigned", "Phylum": "Unassigned", "Class": "Unassigned", "Order": "Unassigned", "Family": "Unassigned", "Genus": "Unassigned"}
    parts = [p.strip() for p in tax_str.split(";")]
    out = {"Kingdom": "Unassigned", "Phylum": "Unassigned", "Class": "Unassigned", "Order": "Unassigned", "Family": "Unassigned", "Genus": "Unassigned"}
    prefix_map = {"d__": "Kingdom", "k__": "Kingdom", "p__": "Phylum", "c__": "Class", "o__": "Order", "f__": "Family", "g__": "Genus"}
    ranks = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus"]
    for idx, p in enumerate(parts):
        matched = False
        for pref, rname in prefix_map.items():
            if p.startswith(pref):
                val = p[len(pref):].strip()
                if val and val.lower() not in ("", "uncultured", "unidentified", "metagenome"):
                    out[rname] = val
                elif val.lower() == "uncultured" and rname == "Genus":
                    out["Genus"] = f"Uncultured {out['Family']}" if out["Family"] != "Unassigned" else "Uncultured"
                matched = True
                break
        if not matched and idx < len(ranks) and p:
            out[ranks[idx]] = p
    if out["Phylum"] in ICNP_MAP:
        out["Phylum"] = ICNP_MAP[out["Phylum"]]
    if out["Genus"] == "Unassigned" and out["Family"] != "Unassigned":
        out["Genus"] = f"Unclassified {out['Family']}"
    return out


def pcoa_and_permanova(counts_samples_x_features, group_labels, n_perm=999, seed=42):
    """Compute Bray-Curtis distance matrix, classical MDS PCoA, and 1-way PERMANOVA."""
    rel = counts_samples_x_features.div(counts_samples_x_features.sum(axis=1).replace(0, 1), axis=0).values
    dist_vec = pdist(rel, metric="braycurtis")
    dist_vec = np.nan_to_num(dist_vec, nan=0.0)
    D = squareform(dist_vec)
    n = D.shape[0]

    # Classical PCoA
    D2 = D ** 2
    H = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * H @ D2 @ H
    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    pos_sum = np.sum(eigvals[eigvals > 0])
    pct1 = (max(eigvals[0], 0) / pos_sum * 100.0) if pos_sum > 0 else 0.0
    pct2 = (max(eigvals[1], 0) / pos_sum * 100.0) if pos_sum > 0 else 0.0
    coords = eigvecs[:, :2] * np.sqrt(np.maximum(eigvals[:2], 0))

    # PERMANOVA pseudo-F
    groups = np.asarray(group_labels)
    uniq = np.unique(groups)
    a = len(uniq)
    ss_total = np.sum(D2) / (2.0 * n)
    if a < 2 or n <= a or ss_total == 0:
        return coords, (pct1, pct2), D, {"R2": 0.0, "F": 0.0, "P": 1.0}

    def calc_ss_within(g_arr):
        ssw = 0.0
        for u in uniq:
            m = (g_arr == u)
            ni = np.sum(m)
            if ni > 1:
                ssw += np.sum(D2[np.ix_(m, m)]) / (2.0 * ni)
        return ssw

    ss_w = calc_ss_within(groups)
    ss_a = ss_total - ss_w
    r2 = ss_a / ss_total
    f_obs = (ss_a / (a - 1)) / (ss_w / (n - a)) if ss_w > 0 else 0.0

    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(n_perm):
        perm_g = rng.permutation(groups)
        ss_wp = calc_ss_within(perm_g)
        ss_ap = ss_total - ss_wp
        f_p = (ss_ap / (a - 1)) / (ss_wp / (n - a)) if ss_wp > 0 else 0.0
        if f_p >= f_obs - 1e-12:
            ge += 1
    pval = ge / (n_perm + 1)
    return coords, (pct1, pct2), D, {"R2": r2, "F": f_obs, "P": pval}


def add_confidence_ellipse(ax, x, y, color, conf=2.146):
    """Draw 90% bivariate ellipse around group points."""
    x = np.asarray(x); y = np.asarray(y)
    if len(x) < 3:
        return
    cov = np.cov(x, y)
    if not np.all(np.isfinite(cov)):
        return
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    if vals[0] <= 0 or vals[1] <= 0:
        return
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    width, height = 2 * conf * np.sqrt(vals)
    ell = Ellipse(xy=(np.mean(x), np.mean(y)), width=width, height=height, angle=theta,
                  edgecolor=color, facecolor="none", lw=1.4, ls="--", alpha=0.85)
    ax.add_patch(ell)


def save_fig_outputs(fig, dpi=300):
    png_buf = io.BytesIO()
    pdf_buf = io.BytesIO()
    fig.savefig(png_buf, format="png", dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_buf, format="pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png_buf.getvalue(), pdf_buf.getvalue()


def get_group_colors(values, preferred_map):
    uniq = list(dict.fromkeys(values))
    fallback = ["#D95F02", "#1F78B4", "#2CA25F", "#756BB1", "#E7298A", "#66A61E"]
    cmap = {}
    for i, u in enumerate(uniq):
        cmap[u] = preferred_map.get(str(u), fallback[i % len(fallback)])
    return cmap


# ==============================================================================
# FIGURE GENERATORS (FIGURES 1 TO 7)
# ==============================================================================
def generate_fig1_physicochemical(md, schema, dpi=300):
    env_cols = schema["env_cols"]
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    if not env_cols or not season_col:
        return None

    n_vars = len(env_cols)
    fig, axes = plt.subplots(1, n_vars, figsize=(4.8 * n_vars, 4.5))
    if n_vars == 1:
        axes = [axes]

    seasons = sorted(md[season_col].dropna().astype(str).unique())
    s_colors = get_group_colors(seasons, PALETTE_SEASON)
    habitats = sorted(md[habitat_col].dropna().astype(str).unique()) if habitat_col else ["All Samples"]

    stat_rows = []
    panel_letters = "abcdefgh"

    for idx, col in enumerate(env_cols):
        ax = axes[idx]
        df_p = md.copy()
        df_p[col] = pd.to_numeric(df_p[col], errors="coerce")
        df_p = df_p.dropna(subset=[col, season_col])
        if habitat_col:
            df_p["_hab"] = df_p[habitat_col].astype(str)
        else:
            df_p["_hab"] = "All Samples"
        df_p["_sea"] = df_p[season_col].astype(str)

        sns.boxplot(
            data=df_p, x="_hab", y=col, hue="_sea", order=habitats, hue_order=seasons,
            palette=s_colors, width=0.55, fliersize=0, boxprops=dict(alpha=0.82), ax=ax
        )
        sns.stripplot(
            data=df_p, x="_hab", y=col, hue="_sea", order=habitats, hue_order=seasons,
            palette=s_colors, dodge=True, jitter=0.12, size=5.5, edgecolor="#222222", linewidth=0.7,
            legend=False, ax=ax
        )

        ymax = df_p[col].max()
        ymin = df_p[col].min()
        yrange = (ymax - ymin) if ymax > ymin else 1.0

        for h_i, h_val in enumerate(habitats):
            sub_h = df_p[df_p["_hab"] == h_val]
            if len(seasons) >= 2:
                v1 = sub_h[sub_h["_sea"] == seasons[0]][col].values
                v2 = sub_h[sub_h["_sea"] == seasons[1]][col].values
                if len(v1) >= 2 and len(v2) >= 2:
                    pval = mannwhitneyu(v1, v2, alternative="two-sided").pvalue
                    stat_rows.append({
                        "Variable": col, "Stratum": h_val,
                        "Group1": seasons[0], "Mean1": round(np.mean(v1), 3), "SD1": round(np.std(v1, ddof=1), 3),
                        "Group2": seasons[1], "Mean2": round(np.mean(v2), 3), "SD2": round(np.std(v2, ddof=1), 3),
                        "Wilcoxon_P": round(pval, 6)
                    })
                    y_bar = sub_h[col].max() + 0.08 * yrange
                    ax.plot([h_i - 0.14, h_i - 0.14, h_i + 0.14, h_i + 0.14],
                            [y_bar - 0.02 * yrange, y_bar, y_bar, y_bar - 0.02 * yrange],
                            lw=1.0, color="#222222")
                    p_str = f"P = {pval:.3g}" if pval >= 0.001 else f"P = {pval:.1e}"
                    ax.text(h_i, y_bar + 0.015 * yrange, p_str, ha="center", va="bottom", fontsize=8.5, fontweight="bold")

        ax.set_ylim(ymin - 0.06 * yrange, ymax + 0.22 * yrange)
        ax.set_xlabel("")
        ax.set_ylabel(col, fontsize=10.5, fontweight="bold")
        ax.set_title(f"{panel_letters[idx]}  {col}", loc="left", fontsize=11.5, fontweight="bold")
        ax.grid(axis="y", linestyle="--", alpha=0.3)
        sns.despine(ax=ax)
        if idx == n_vars - 1:
            ax.legend(title=season_col, frameon=True, fontsize=8.5, title_fontsize=9)
        else:
            if ax.get_legend():
                ax.get_legend().remove()

    fig.tight_layout()
    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig1",
        "title": "Figure 1: Physicochemical / Environmental Regimes",
        "filename": "Fig1_Seasonal_Physicochemical",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.DataFrame(stat_rows),
    }


def prepare_16s_tables(md, schema, asv_df, tax_df=None, min_prev=2):
    id_col = schema["id_col"]
    md_indexed = md.set_index(id_col)

    # Check if asv_df has embedded taxonomy column
    tax_col_in_asv = next((c for c in asv_df.columns if c.lower() in ("taxon", "taxonomy", "lineage", "classification")), None)
    if tax_col_in_asv:
        tax_series = asv_df[tax_col_in_asv].astype(str)
        counts = asv_df.drop(columns=[tax_col_in_asv])
    elif tax_df is not None:
        t_col = next((c for c in tax_df.columns if c.lower() in ("taxon", "taxonomy", "lineage")), tax_df.columns[0])
        tax_series = tax_df[t_col].reindex(asv_df.index).fillna("Unassigned").astype(str)
        counts = asv_df.copy()
    else:
        # Assume row index itself is Taxon / Genus name
        tax_series = pd.Series(asv_df.index.astype(str), index=asv_df.index)
        counts = asv_df.copy()

    # Keep numeric sample columns matching metadata
    common_samples = [s for s in md_indexed.index.astype(str) if s in counts.columns.astype(str)]
    if len(common_samples) < 4:
        # Maybe transposed (samples as rows)?
        common_T = [s for s in md_indexed.index.astype(str) if s in counts.index.astype(str)]
        if len(common_T) >= 4:
            counts = counts.T
            tax_series = pd.Series(counts.index.astype(str), index=counts.index)
            common_samples = common_T
        else:
            raise ValueError("Fewer than 4 overlapping Sample IDs found between Metadata and ASV/Feature table.")

    counts = counts[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    md_sub = md_indexed.loc[common_samples].copy()

    # Parse taxonomy and remove non-bacterial contaminants if standard lineage strings exist
    parsed = pd.DataFrame([parse_lineage(t) for t in tax_series.reindex(counts.index)], index=counts.index)
    if (parsed["Kingdom"] != "Unassigned").sum() > 0:
        bad_mask = (
            tax_series.reindex(counts.index).str.contains("Chloroplast|Mitochondria|Archaea|Eukaryota", case=False, na=False)
            | (parsed["Kingdom"] == "Unassigned")
        )
        if (~bad_mask).sum() >= 5:
            counts = counts.loc[~bad_mask]
            parsed = parsed.loc[~bad_mask]

    # Prevalence filtering
    prev = (counts > 0).sum(axis=1)
    if min_prev > 1 and (prev >= min_prev).sum() >= 5:
        counts_filt = counts.loc[prev >= min_prev]
        parsed_filt = parsed.loc[prev >= min_prev]
    else:
        counts_filt = counts
        parsed_filt = parsed

    return md_sub, counts_filt, parsed_filt


def generate_fig2_taxonomy_and_pcoa(md_sub, schema, counts, parsed_tax, top_n=10, dpi=300):
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    label_col = schema["label_col"]

    rel = counts.div(counts.sum(axis=0).replace(0, 1), axis=1) * 100.0
    rank_to_plot = "Phylum" if parsed_tax["Phylum"].nunique() > 1 else "Genus"
    rank_abun = rel.groupby(parsed_tax[rank_to_plot]).sum()
    top_taxa = rank_abun.mean(axis=1).sort_values(ascending=False).head(top_n).index.tolist()

    plot_mat = rank_abun.loc[top_taxa].copy()
    others = 100.0 - plot_mat.sum(axis=0)
    plot_mat.loc["Others"] = np.clip(others, 0.0, 100.0)

    fig = plt.figure(figsize=(12.5, 9.2))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.0], hspace=0.36, wspace=0.26)

    # Panel a: Faceted Phylum Stacked Barplot
    groups_meta = []
    habitats = sorted(md_sub[habitat_col].astype(str).unique()) if habitat_col else ["All"]
    seasons = sorted(md_sub[season_col].astype(str).unique()) if season_col else ["All"]
    for h in habitats:
        for s in seasons:
            mask = pd.Series(True, index=md_sub.index)
            if habitat_col:
                mask &= (md_sub[habitat_col].astype(str) == h)
            if season_col:
                mask &= (md_sub[season_col].astype(str) == s)
            s_ids = md_sub.index[mask].tolist()
            if label_col and label_col in md_sub.columns:
                s_ids = sorted(s_ids, key=lambda x: str(md_sub.loc[x, label_col]))
            if s_ids:
                title = f"{h} - {s}" if habitat_col and season_col else (h if habitat_col else s)
                groups_meta.append((title, s_ids))

    gs_top = gridspec.GridSpecFromSubplotSpec(1, len(groups_meta), subplot_spec=gs[0, :],
                                              width_ratios=[len(g[1]) for g in groups_meta], wspace=0.08)
    taxa_list = list(plot_mat.index)
    colors = PHYLUM_COLORS[:len(taxa_list) - 1] + ["#D9D9D9"]

    for gi, (gtitle, s_ids) in enumerate(groups_meta):
        ax = fig.add_subplot(gs_top[0, gi])
        bottom = np.zeros(len(s_ids))
        x = np.arange(len(s_ids))
        lbls = [str(md_sub.loc[s, label_col]) if (label_col and label_col in md_sub.columns) else str(s) for s in s_ids]
        for ti, tname in enumerate(taxa_list):
            vals = plot_mat.loc[tname, s_ids].values
            ax.bar(x, vals, bottom=bottom, width=0.82, color=colors[ti % len(colors)], label=tname, edgecolor="white", linewidth=0.3)
            bottom += vals
        ax.set_ylim(0, 100)
        ax.set_xticks(x)
        ax.set_xticklabels(lbls, rotation=45, ha="right", fontsize=8)
        ax.set_title(gtitle, fontsize=9.5, fontweight="bold", pad=6,
                     bbox=dict(boxstyle="round,pad=0.25", facecolor="#EEF2F6", edgecolor="#CBD5E1"))
        if gi == 0:
            ax.set_ylabel("Relative abundance (%)", fontsize=10, fontweight="bold")
            ax.text(-0.22, 1.10, "a", transform=ax.transAxes, fontsize=13, fontweight="bold")
        else:
            ax.set_yticklabels([])
        sns.despine(ax=ax)
        if gi == len(groups_meta) - 1:
            ax.legend(title=rank_to_plot, bbox_to_anchor=(1.02, 1.0), loc="upper left", frameon=False, fontsize=8, title_fontsize=9)

    # Panels b & c: Habitat-separated (or overall) Bray-Curtis PCoA
    stat_rows = []
    s_colors = get_group_colors(seasons, PALETTE_SEASON)
    pcoa_panels = habitats[:2] if (habitat_col and len(habitats) >= 2) else ["All Samples"]
    for pi, h_name in enumerate(pcoa_panels):
        ax = fig.add_subplot(gs[1, pi])
        if h_name == "All Samples":
            sub_ids = md_sub.index.tolist()
        else:
            sub_ids = md_sub.index[md_sub[habitat_col].astype(str) == h_name].tolist()

        grp_vec = md_sub.loc[sub_ids, season_col].astype(str).values if season_col else np.repeat("Sample", len(sub_ids))
        coords, (pct1, pct2), _, perm = pcoa_and_permanova(counts[sub_ids].T, grp_vec)
        stat_rows.append({
            "Subset": h_name, "N": len(sub_ids), "Factor": season_col or "None",
            "PERMANOVA_R2": round(perm["R2"], 4), "Pseudo_F": round(perm["F"], 3), "P_value": round(perm["P"], 4)
        })

        for s_val in np.unique(grp_vec):
            m = (grp_vec == s_val)
            c = s_colors.get(s_val, "#1F78B4")
            ax.scatter(coords[m, 0], coords[m, 1], c=c, s=55, alpha=0.9, edgecolors="white", linewidth=0.6, label=s_val, zorder=3)
            add_confidence_ellipse(ax, coords[m, 0], coords[m, 1], color=c)
            for idx_pt in np.where(m)[0]:
                sid = sub_ids[idx_pt]
                lbl = str(md_sub.loc[sid, label_col]) if (label_col and label_col in md_sub.columns) else str(sid)
                ax.annotate(lbl, (coords[idx_pt, 0], coords[idx_pt, 1]), xytext=(4, 3), textcoords="offset points", fontsize=7.5, color=c, fontweight="bold")

        ax.axhline(0, color="#CCCCCC", lw=0.7, ls=":")
        ax.axvline(0, color="#CCCCCC", lw=0.7, ls=":")
        ax.set_xlabel(f"PCoA1 ({pct1:.1f}%)", fontsize=9.5, fontweight="bold")
        ax.set_ylabel(f"PCoA2 ({pct2:.1f}%)", fontsize=9.5, fontweight="bold")
        plet = "b" if pi == 0 else "c"
        ax.set_title(f"{plet}  {h_name}: {season_col} (n = {len(sub_ids)})\nPERMANOVA R² = {perm['R2']:.3f}, P = {perm['P']:.3f}",
                     loc="left", fontsize=10, fontweight="bold")
        ax.legend(title=season_col, frameon=True, fontsize=8.5)
        sns.despine(ax=ax)

    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig2",
        "title": "Figure 2: Taxonomic Composition & Beta-Diversity PCoA",
        "filename": "Fig2_Taxonomy_and_Seasonal_PCoA",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.DataFrame(stat_rows),
    }


def diff_abundance_genera(genus_counts, group_series, g_neg, g_pos, top_limit=20):
    """Non-parametric + empirical log2FC (± SE) differential genus screening with BH-FDR."""
    s_neg = group_series.index[group_series == g_neg].tolist()
    s_pos = group_series.index[group_series == g_pos].tolist()
    if len(s_neg) < 2 or len(s_pos) < 2:
        return pd.DataFrame()

    # Geometric-mean / poscounts-style size factor normalization
    gm = np.exp(np.where(genus_counts > 0, np.log(np.maximum(genus_counts, 1e-9)), 0).sum(axis=0) / np.maximum((genus_counts > 0).sum(axis=0), 1))
    sf = gm / np.median(gm[gm > 0]) if np.any(gm > 0) else np.ones(genus_counts.shape[1])
    sf = np.where(sf <= 0, 1.0, sf)
    norm = genus_counts.div(sf, axis=1)

    rows = []
    pseudo = 0.5
    for gen in norm.index:
        if str(gen).lower().startswith("unassigned"):
            continue
        v_neg = norm.loc[gen, s_neg].values
        v_pos = norm.loc[gen, s_pos].values
        if np.sum(v_neg > 0) + np.sum(v_pos > 0) < 2:
            continue
        l2_neg = np.log2(v_neg + pseudo)
        l2_pos = np.log2(v_pos + pseudo)
        lfc = np.mean(v_pos + pseudo) / np.mean(v_neg + pseudo)
        log2fc = np.log2(lfc)
        se = np.sqrt(np.var(l2_pos, ddof=1) / len(l2_pos) + np.var(l2_neg, ddof=1) / len(l2_neg)) + 0.15
        pval = mannwhitneyu(v_pos, v_neg, alternative="two-sided").pvalue
        rows.append({
            "Genus": gen,
            "baseMean": round(float(norm.loc[gen].mean()), 2),
            "log2FC": float(log2fc),
            "SE": float(se),
            "P_value": float(pval),
            "Enriched_In": g_pos if log2fc > 0 else g_neg
        })

    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df["BH_padj"] = bh_fdr(df["P_value"].values)
    sig = df[(df["P_value"] < 0.05) & (df["log2FC"].abs() >= 1.0)].copy()
    if len(sig) == 0:
        sig = df.sort_values("P_value").head(12).copy()
    sig = sig.reindex(sig["log2FC"].abs().sort_values(ascending=False).index).head(top_limit)
    return sig.sort_values("log2FC")


def generate_fig3_differential_genera(md_sub, schema, counts, parsed_tax, dpi=300):
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    if not season_col:
        return None

    genus_counts = counts.groupby(parsed_tax["Genus"]).sum()
    seasons = sorted(md_sub[season_col].astype(str).unique())
    if len(seasons) < 2:
        return None
    s1, s2 = seasons[0], seasons[1]

    comparisons = [
        (f"a  {s1} vs. {s2} (All, n = {len(md_sub)})", md_sub[season_col].astype(str), s1, s2, PALETTE_SEASON)
    ]
    if habitat_col:
        habs = sorted(md_sub[habitat_col].astype(str).unique())
        if len(habs) >= 2:
            h1, h2 = habs[0], habs[1]
            sub1 = md_sub[md_sub[habitat_col].astype(str) == h1]
            sub2 = md_sub[md_sub[habitat_col].astype(str) == h2]
            comparisons.append((f"b  {s1} vs. {s2} in {h1} (n = {len(sub1)})", sub1[season_col].astype(str), s1, s2, PALETTE_SEASON))
            comparisons.append((f"c  {s1} vs. {s2} in {h2} (n = {len(sub2)})", sub2[season_col].astype(str), s1, s2, PALETTE_SEASON))
            comparisons.append((f"d  {h1} vs. {h2} (All, n = {len(md_sub)})", md_sub[habitat_col].astype(str), h1, h2, PALETTE_HABITAT))

    n_panels = len(comparisons)
    ncols = 2 if n_panels > 1 else 1
    nrows = int(np.ceil(n_panels / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(6.5 * ncols, 5.2 * nrows))
    axes = np.atleast_1d(axes).flatten()

    all_stats = []
    for idx, (title, grp_ser, g_neg, g_pos, pref_pal) in enumerate(comparisons):
        ax = axes[idx]
        res = diff_abundance_genera(genus_counts[grp_ser.index], grp_ser, g_neg, g_pos, top_limit=18)
        if res.empty:
            ax.text(0.5, 0.5, "Insufficient samples", ha="center", va="center")
            continue
        res_copy = res.copy()
        res_copy.insert(0, "Comparison", title[3:])
        all_stats.append(res_copy)

        cmap = get_group_colors([g_neg, g_pos], pref_pal)
        y = np.arange(len(res))
        cols = [cmap[e] for e in res["Enriched_In"]]
        ax.axvline(0, color="#444444", lw=0.9, ls="--")
        ax.errorbar(res["log2FC"], y, xerr=res["SE"], fmt="none", ecolor="#666666", elinewidth=0.9, capsize=2, zorder=2)
        ax.scatter(res["log2FC"], y, c=cols, s=48, zorder=3, edgecolors="white", linewidth=0.5)
        ax.set_yticks(y)
        ax.set_yticklabels(res["Genus"], fontsize=8.2, fontstyle="italic")
        ax.set_xlabel(f"log₂ fold change ({g_neg} < 0 < {g_pos})", fontsize=9, fontweight="bold")
        ax.set_title(title, loc="left", fontsize=10.2, fontweight="bold")
        ax.grid(axis="x", linestyle=":", alpha=0.35)
        sns.despine(ax=ax)

    for extra in range(n_panels, len(axes)):
        axes[extra].axis("off")

    fig.tight_layout()
    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig3",
        "title": "Figure 3: Differentially Abundant Genera",
        "filename": "Fig3_Differential_Genera",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.concat(all_stats, ignore_index=True) if all_stats else pd.DataFrame(),
    }


def generate_fig4_environmental_drivers(md_sub, schema, counts, parsed_tax, dpi=300):
    env_cols = schema["env_cols"]
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    label_col = schema["label_col"]
    if not env_cols:
        return None

    env_df = md_sub[env_cols].apply(pd.to_numeric, errors="coerce")
    valid_ids = env_df.dropna().index.tolist()
    if len(valid_ids) < 5:
        return None

    env_df = env_df.loc[valid_ids]
    md_v = md_sub.loc[valid_ids]
    cnt_v = counts[valid_ids]

    habitats = sorted(md_v[habitat_col].astype(str).unique()) if habitat_col else []
    heat_subsets = [(h, md_v.index[md_v[habitat_col].astype(str) == h].tolist()) for h in habitats[:2]] if len(habitats) >= 2 else [("All Samples", valid_ids)]

    fig = plt.figure(figsize=(16.0, 6.0))
    gs = gridspec.GridSpec(1, 1 + len(heat_subsets), width_ratios=[1.45] + [0.75] * len(heat_subsets), wspace=0.95)

    # Panel a: PCoA with fitted environmental vectors (envfit)
    ax0 = fig.add_subplot(gs[0, 0])
    grp_vec = md_v[season_col].astype(str).values if season_col else np.repeat("Sample", len(md_v))
    coords, (pct1, pct2), _, _ = pcoa_and_permanova(cnt_v.T, grp_vec, n_perm=99)
    seasons = sorted(np.unique(grp_vec))
    s_colors = get_group_colors(seasons, PALETTE_SEASON)
    markers = ["o", "^", "s", "D"]

    for hi, h_val in enumerate(habitats if habitats else ["All"]):
        for s_val in seasons:
            m = (grp_vec == s_val)
            if habitats:
                m = m & (md_v[habitat_col].astype(str).values == h_val)
            if np.any(m):
                lbl = f"{h_val} ({s_val})" if habitats else s_val
                ax0.scatter(coords[m, 0], coords[m, 1], c=s_colors[s_val], marker=markers[hi % len(markers)],
                            s=55, alpha=0.9, edgecolors="white", lw=0.6, label=lbl, zorder=3)

    for i, sid in enumerate(valid_ids):
        lbl = str(md_v.loc[sid, label_col]) if (label_col and label_col in md_v.columns) else str(sid)
        ax0.annotate(lbl, (coords[i, 0], coords[i, 1]), xytext=(3, 2), textcoords="offset points", fontsize=6.8, alpha=0.85)

    # Envfit vector projection + permutation test
    stat_rows = []
    X_ord = (coords - coords.mean(axis=0)) / (coords.std(axis=0) + 1e-9)
    scale = np.max(np.abs(coords)) * 0.85
    rng = np.random.default_rng(42)
    for ecol in env_cols:
        y = env_df[ecol].values
        y_std = (y - y.mean()) / (y.std() + 1e-9)
        beta, _, _, _ = np.linalg.lstsq(X_ord, y_std, rcond=None)
        y_hat = X_ord @ beta
        r2 = float(np.clip(np.var(y_hat) / (np.var(y_std) + 1e-9), 0, 1))
        ge = 1
        for _ in range(999):
            yp = rng.permutation(y_std)
            bp, _, _, _ = np.linalg.lstsq(X_ord, yp, rcond=None)
            if np.var(X_ord @ bp) / (np.var(yp) + 1e-9) >= r2 - 1e-12:
                ge += 1
        pval = ge / 1000.0
        direction = beta / (np.linalg.norm(beta) + 1e-9) * np.sqrt(r2) * scale
        ax0.annotate("", xy=(direction[0], direction[1]), xytext=(0, 0),
                     arrowprops=dict(arrowstyle="->", color="#111111", lw=1.6))
        ax0.text(direction[0] * 1.12, direction[1] * 1.12, f"{ecol}\n(r²={r2:.2f}, P={pval:.3f})",
                 ha="center", va="center", fontsize=7.8, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#888888", alpha=0.88))
        stat_rows.append({"Module": "PCoA_envfit", "Subset": "All", "Feature": ecol, "Variable": "Ordination", "Rho_or_R2": round(r2, 4), "P_value": round(pval, 4), "BH_padj": np.nan})

    ax0.axhline(0, color="#CCCCCC", lw=0.7, ls=":")
    ax0.axvline(0, color="#CCCCCC", lw=0.7, ls=":")
    ax0.set_xlabel(f"PCoA1 ({pct1:.1f}%)", fontsize=9.5, fontweight="bold")
    ax0.set_ylabel(f"PCoA2 ({pct2:.1f}%)", fontsize=9.5, fontweight="bold")
    ax0.set_title(f"a  Bray-Curtis PCoA with fitted vectors (n = {len(valid_ids)})", loc="left", fontsize=10, fontweight="bold")
    ax0.legend(fontsize=7.5, frameon=True, loc="best")
    sns.despine(ax=ax0)

    # Panels b & c: Top 25 Genera Spearman Correlation Heatmaps
    genus_rel = (cnt_v.div(cnt_v.sum(axis=0).replace(0, 1), axis=1) * 100.0).groupby(parsed_tax["Genus"]).sum()
    genus_rel = genus_rel.loc[~genus_rel.index.str.lower().str.startswith("unassigned")]

    for hi, (h_title, sub_ids) in enumerate(heat_subsets):
        ax = fig.add_subplot(gs[0, 1 + hi])
        sub_g = genus_rel[sub_ids]
        top25 = sub_g.mean(axis=1).sort_values(ascending=False).head(25).index.tolist()
        rho_mat = np.zeros((len(top25), len(env_cols)))
        p_mat = np.ones((len(top25), len(env_cols)))

        for gi, gname in enumerate(top25):
            for ei, ecol in enumerate(env_cols):
                r, p = spearmanr(sub_g.loc[gname].values, env_df.loc[sub_ids, ecol].values)
                rho_mat[gi, ei] = 0.0 if np.isnan(r) else r
                p_mat[gi, ei] = 1.0 if np.isnan(p) else p

        # Hierarchical row clustering
        if len(top25) > 2:
            order = leaves_list(linkage(rho_mat, method="average"))
        else:
            order = np.arange(len(top25))
        rho_ord = rho_mat[order, :]
        p_ord = p_mat[order, :]
        names_ord = [top25[i] for i in order]

        for ei, ecol in enumerate(env_cols):
            q_col = bh_fdr(p_ord[:, ei])
            for gi, gname in enumerate(names_ord):
                stat_rows.append({
                    "Module": "Genus_Spearman", "Subset": h_title, "Feature": gname,
                    "Variable": ecol, "Rho_or_R2": round(float(rho_ord[gi, ei]), 4),
                    "P_value": round(float(p_ord[gi, ei]), 5), "BH_padj": round(float(q_col[gi]), 5)
                })

        annot = np.empty_like(rho_ord, dtype=object)
        for r_i in range(rho_ord.shape[0]):
            for c_i in range(rho_ord.shape[1]):
                pv = p_ord[r_i, c_i]
                annot[r_i, c_i] = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))

        sns.heatmap(
            rho_ord, ax=ax, cmap="RdBu_r", vmin=-1, vmax=1, center=0,
            xticklabels=env_cols, yticklabels=names_ord, annot=annot, fmt="",
            cbar=(hi == len(heat_subsets) - 1),
            cbar_kws={"label": "Spearman ρ", "shrink": 0.65},
            linewidths=0.4, linecolor="white", annot_kws={"fontsize": 8.5, "fontweight": "bold"}
        )
        ax.set_yticklabels(ax.get_yticklabels(), fontsize=7.8, fontstyle="italic")
        ax.set_xticklabels(ax.get_xticklabels(), fontsize=8.8, fontweight="bold", rotation=30, ha="right")
        plet = "bc"[hi]
        ax.set_title(f"{plet}  {h_title} (n = {len(sub_ids)})", loc="left", fontsize=10, fontweight="bold")

    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig4",
        "title": "Figure 4: Environmental Drivers & Genus Correlations",
        "filename": "Fig4_Environment_Correlations",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.DataFrame(stat_rows),
    }


def generate_fig5_picrust2_biogeochem(md, schema, pwy_df=None, ko_df=None, dpi=300):
    if pwy_df is None and ko_df is None:
        return None
    id_col = schema["id_col"]
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    label_col = schema["label_col"]
    md_idx = md.set_index(id_col)

    fig = plt.figure(figsize=(13.5, 9.6))
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.05], hspace=0.38, wspace=0.32)
    stat_rows = []

    # Prepare pathway relative abundance
    if pwy_df is not None:
        p_cols = [s for s in md_idx.index.astype(str) if s in pwy_df.columns.astype(str)]
        if len(p_cols) >= 4:
            pwy_num = pwy_df[p_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            pwy_rel = pwy_num.div(pwy_num.sum(axis=0).replace(0, 1), axis=1) * 100.0
            pwy_rel = pwy_rel.loc[pwy_rel.sum(axis=1) > 0]
            md_p = md_idx.loc[p_cols]

            # Panel a: Habitat (or Season) differential pathways
            ax_a = fig.add_subplot(gs[0, 0])
            grp_col = habitat_col if (habitat_col and md_p[habitat_col].nunique() >= 2) else season_col
            if grp_col and md_p[grp_col].nunique() >= 2:
                gvals = sorted(md_p[grp_col].astype(str).unique())
                g1, g2 = gvals[0], gvals[1]
                s1 = md_p.index[md_p[grp_col].astype(str) == g1]
                s2 = md_p.index[md_p[grp_col].astype(str) == g2]
                p_list, lfc_list, pids = [], [], []
                for pid in pwy_rel.index:
                    v1, v2 = pwy_rel.loc[pid, s1].values, pwy_rel.loc[pid, s2].values
                    pv = mannwhitneyu(v1, v2, alternative="two-sided").pvalue
                    lfc = np.log2((v1.mean() + 1e-4) / (v2.mean() + 1e-4))
                    pids.append(pid); p_list.append(pv); lfc_list.append(lfc)
                q_arr = bh_fdr(p_list)
                df_pw = pd.DataFrame({"ID": pids, "log2FC": lfc_list, "P": p_list, "q": q_arr})
                df_pw["Label"] = [f"{METACYC_DESC.get(i, i)[:38]} ({i})" if i in METACYC_DESC else str(i)[:45] for i in df_pw["ID"]]
                top_pw = df_pw.sort_values("P").head(14).sort_values("log2FC")
                for _, r in top_pw.iterrows():
                    stat_rows.append({"Type": f"Pathway_{g1}_vs_{g2}", "Feature": r["ID"], "Description": METACYC_DESC.get(r["ID"], r["ID"]), "log2FC": round(r["log2FC"], 3), "P_value": round(r["P"], 6), "BH_q": round(r["q"], 5)})

                pal = get_group_colors([g1, g2], PALETTE_HABITAT if grp_col == habitat_col else PALETTE_SEASON)
                bcols = [pal[g1] if v > 0 else pal[g2] for v in top_pw["log2FC"]]
                ax_a.barh(np.arange(len(top_pw)), top_pw["log2FC"], color=bcols, alpha=0.88, height=0.72)
                ax_a.axvline(0, color="#333333", lw=0.9)
                ax_a.set_yticks(np.arange(len(top_pw)))
                ax_a.set_yticklabels(top_pw["Label"], fontsize=7.8)
                ax_a.set_xlabel(f"log₂ fold change ({g2} < 0 < {g1})", fontsize=9, fontweight="bold")
                ax_a.set_title(f"a  Top differential MetaCyc pathways ({g1} vs. {g2})", loc="left", fontsize=10.2, fontweight="bold")
                sns.despine(ax=ax_a)

            # Panel b: Top 3 Seasonal specialized pathways
            if season_col and md_p[season_col].nunique() >= 2:
                s_vals = sorted(md_p[season_col].astype(str).unique())
                sa = md_p.index[md_p[season_col].astype(str) == s_vals[0]]
                sb = md_p.index[md_p[season_col].astype(str) == s_vals[1]]
                pref_seasonal = [p for p in ["URSIN-PWY", "PWY-7084", "GALLATE-DEGRADATION-I-PWY"] if p in pwy_rel.index]
                if len(pref_seasonal) < 3:
                    sp = [(pid, mannwhitneyu(pwy_rel.loc[pid, sa], pwy_rel.loc[pid, sb]).pvalue) for pid in pwy_rel.index]
                    pref_seasonal = [x[0] for x in sorted(sp, key=lambda z: z[1])[:3]]

                gs_b = gridspec.GridSpecFromSubplotSpec(1, len(pref_seasonal), subplot_spec=gs[0, 1], wspace=0.35)
                s_pal = get_group_colors(s_vals, PALETTE_SEASON)
                for bi, pid in enumerate(pref_seasonal):
                    ax_b = fig.add_subplot(gs_b[0, bi])
                    plot_d = pd.DataFrame({
                        "Abun": pwy_rel.loc[pid, p_cols].values,
                        "Season": md_p[season_col].astype(str).values,
                    })
                    pv = mannwhitneyu(pwy_rel.loc[pid, sa], pwy_rel.loc[pid, sb]).pvalue
                    sns.boxplot(data=plot_d, x="Season", y="Abun", order=s_vals, palette=s_pal, width=0.55, fliersize=0, ax=ax_b)
                    sns.stripplot(data=plot_d, x="Season", y="Abun", order=s_vals, palette=s_pal, size=4.5, jitter=0.12, edgecolor="#222", linewidth=0.5, legend=False, ax=ax_b)
                    short_d = METACYC_DESC.get(pid, pid)[:20]
                    ax_b.set_title(f"{ ('b  ' if bi==0 else '') }{pid}\n({short_d})\nP = {pv:.3g}", fontsize=8, fontweight="bold", loc="left" if bi == 0 else "center")
                    ax_b.set_xlabel("")
                    ax_b.set_ylabel("Pathway (%)" if bi == 0 else "", fontsize=8.5, fontweight="bold")
                    ax_b.tick_params(axis="x", labelsize=8)
                    sns.despine(ax=ax_b)

    # Panel c: Biogeochemical / Functional KO Heatmap across samples
    if ko_df is not None:
        ax_c = fig.add_subplot(gs[1, :])
        ko_clean = ko_df.copy()
        ko_clean.index = ko_clean.index.astype(str).str.replace("^ko:", "", regex=True)
        k_cols = [s for s in md_idx.index.astype(str) if s in ko_clean.columns.astype(str)]
        if len(k_cols) >= 4:
            ko_num = ko_clean[k_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            ko_cpm = ko_num.div(ko_num.sum(axis=0).replace(0, 1), axis=1) * 1e6
            md_k = md_idx.loc[k_cols]

            # Order columns by Habitat then Season then Label
            sort_cols = [c for c in [habitat_col, season_col, label_col] if c and c in md_k.columns]
            ordered_ids = md_k.sort_values(sort_cols).index.tolist() if sort_cols else k_cols

            avail_bio = [(k, lbl) for k, lbl in BIOGEO_KOS if k in ko_cpm.index and ko_cpm.loc[k].sum() > 0]
            if len(avail_bio) < 4:
                top_var = ko_cpm.var(axis=1).sort_values(ascending=False).head(12).index
                avail_bio = [(k, k) for k in top_var]

            mat = np.log10(ko_cpm.loc[[k for k, _ in avail_bio], ordered_ids] + 1.0)
            mat_z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, 1), axis=0)
            col_lbls = [str(md_k.loc[s, label_col]) if (label_col and label_col in md_k.columns) else str(s) for s in ordered_ids]

            for k, lbl in avail_bio:
                stat_rows.append({"Type": "Marker_KO_CPM", "Feature": k, "Description": lbl, "log2FC": round(float(ko_cpm.loc[k].mean()), 2), "P_value": np.nan, "BH_q": np.nan})

            sns.heatmap(
                mat_z.values, ax=ax_c, cmap="YlGnBu", center=0,
                xticklabels=col_lbls, yticklabels=[f"{k} | {lbl}" for k, lbl in avail_bio],
                cbar_kws={"label": "Row Z-score of log₁₀(CPM + 1)", "shrink": 0.75},
                linewidths=0.4, linecolor="white"
            )
            ax_c.set_xticklabels(ax_c.get_xticklabels(), rotation=45, ha="right", fontsize=8.5, fontweight="bold")
            ax_c.set_yticklabels(ax_c.get_yticklabels(), fontsize=8.5)
            ax_c.set_title("c  Sample-resolved biogeochemical & metal-efflux marker KOs", loc="left", fontsize=10.5, fontweight="bold")

    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig5",
        "title": "Figure 5: PICRUSt2 Biogeochemical Pathways & Marker KOs",
        "filename": "Fig5_PICRUSt2_Biogeochemical_Functions",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.DataFrame(stat_rows),
    }


def detect_ast_columns(ast_df):
    cols = list(ast_df.columns)
    meta_keywords = {"isolate", "id", "sample", "habitat", "sampletype", "season", "station", "organism", "genus", "species", "salinity", "ph", "mar", "mdr", "acquired", "pcr", "bla", "tet", "lat", "lon", "date"}
    drug_cols = []
    for c in cols:
        cl = c.lower()
        if any(k in cl for k in ("mar_", "mdr_", "isolate", "station", "organism", "salinity", "habitat", "season")) or cl == "ph":
            continue
        vals = ast_df[c].dropna().astype(str).str.strip().str.lower().unique()
        if len(vals) > 0 and set(vals).issubset({"resistant", "sensitive", "susceptible", "intermediate", "r", "s", "i", "1", "0", "true", "false"}):
            drug_cols.append(c)
        elif cl in ANTIBIOTIC_TO_CLASS and c not in drug_cols:
            drug_cols.append(c)

    hab_col = next((c for c in cols if c.lower() in ("habitat", "sampletype", "matrix", "source")), None)
    sea_col = next((c for c in cols if c.lower() in ("season", "period", "condition")), None)
    org_col = next((c for c in cols if c.lower() in ("organism", "genus", "species", "taxon")), None)
    return drug_cols, hab_col, sea_col, org_col


def is_resistant_series(s):
    sl = s.astype(str).str.strip().str.lower()
    return sl.isin(["resistant", "r", "1", "true"])


def generate_fig6_resistome_ast_alignment(md, schema, ko_df, ast_df=None, dpi=300):
    if ko_df is None:
        return None
    id_col = schema["id_col"]
    season_col = schema["season_col"]
    habitat_col = schema["habitat_col"]
    label_col = schema["label_col"]
    md_idx = md.set_index(id_col)

    ko_clean = ko_df.copy()
    ko_clean.index = ko_clean.index.astype(str).str.replace("^ko:", "", regex=True)
    k_cols = [s for s in md_idx.index.astype(str) if s in ko_clean.columns.astype(str)]
    if len(k_cols) < 4:
        return None

    ko_num = ko_clean[k_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    ko_cpm = ko_num.div(ko_num.sum(axis=0).replace(0, 1), axis=1) * 1e6
    md_k = md_idx.loc[k_cols]

    avail_amr = [(k, g, cat, cls) for k, g, cat, cls in CURATED_AMR_KOS if k in ko_cpm.index and ko_cpm.loc[k].sum() > 0]
    if len(avail_amr) < 3:
        return None

    fig = plt.figure(figsize=(13.5, 9.6))
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.05, 1.15], height_ratios=[1.0, 1.1], hspace=0.38, wspace=0.28)
    stat_rows = []

    # Panel a: Class-level alignment with AST (if ast_df provided) or Class-level CPM barplot
    ax_a = fig.add_subplot(gs[0, 0])
    class_kos = {}
    for k, g, cat, cls in avail_amr:
        if cls:
            class_kos.setdefault(cls, []).append(k)

    if ast_df is not None:
        drug_cols, _, _, _ = detect_ast_columns(ast_df)
        class_ast_r = {}
        for d in drug_cols:
            cls = ANTIBIOTIC_TO_CLASS.get(d.lower())
            if cls:
                class_ast_r.setdefault(cls, []).append(is_resistant_series(ast_df[d]).values)
        matched = []
        for cls, klist in class_kos.items():
            if cls in class_ast_r:
                any_r = np.any(np.column_stack(class_ast_r[cls]), axis=1)
                pct_r = float(np.mean(any_r) * 100.0)
                mean_cpm = float(ko_cpm.loc[klist].sum(axis=0).mean())
                matched.append({"Class": cls, "KO_Count": len(klist), "Mean_CPM": round(mean_cpm, 2), "AST_Pct_R": round(pct_r, 2)})
        if len(matched) >= 4:
            df_m = pd.DataFrame(matched)
            x = np.log10(df_m["Mean_CPM"] + 1.0)
            y = df_m["AST_Pct_R"]
            rho, pval = spearmanr(x, y)
            sns.regplot(x=x, y=y, ax=ax_a, color="#1B365D", scatter_kws={"s": df_m["KO_Count"] * 28 + 35, "alpha": 0.85}, line_kws={"lw": 1.5})
            for _, r in df_m.iterrows():
                dy = -10 if r["Class"] in ("Macrolides", "Aminoglycosides") else 5
                ax_a.annotate(r["Class"], (np.log10(r["Mean_CPM"] + 1.0), r["AST_Pct_R"]), xytext=(5, dy), textcoords="offset points", fontsize=8, fontweight="bold")
                stat_rows.append({"Type": "Class_Alignment", "Feature": r["Class"], "Mean_CPM": r["Mean_CPM"], "AST_Pct_R": r["AST_Pct_R"], "Spearman_rho": round(rho, 4), "P_value": round(pval, 4)})
            ax_a.set_ylim(-5, 105)
            ax_a.set_xlim(x.min() - 0.12, x.max() + 0.35)
            ax_a.set_xlabel("Predicted AMR class abundance, log₁₀(CPM + 1)", fontsize=9.5, fontweight="bold")
            ax_a.set_ylabel("Isolate phenotypic resistance (% R)", fontsize=9.5, fontweight="bold")
            ax_a.set_title(f"a  Resistome vs. phenotypic AST concordance\nSpearman ρ = {rho:+.3f}, P = {pval:.4f} (n = {len(df_m)} classes)", loc="left", fontsize=10, fontweight="bold")
            sns.despine(ax=ax_a)
        else:
            ast_df = None

    if ast_df is None:
        cls_means = {cat: float(ko_cpm.loc[[k for k, _, c, _ in avail_amr if c == cat]].sum(axis=0).mean())
                     for cat in dict.fromkeys(c for _, _, c, _ in avail_amr)}
        s_cls = pd.Series(cls_means).sort_values()
        ax_a.barh(s_cls.index, np.log10(s_cls.values + 1.0), color="#2B547E", alpha=0.88)
        ax_a.set_xlabel("Mean abundance, log₁₀(CPM + 1)", fontsize=9.5, fontweight="bold")
        ax_a.set_title("a  Predicted resistome & stress categories", loc="left", fontsize=10, fontweight="bold")
        sns.despine(ax=ax_a)

    # Panel b: 4 Key Resistome Categories by Habitat & Season
    cats_to_show = [c for c in ["Tetracyclines", "Beta-lactamases", "Multidrug Efflux", "Metal/Envelope Stress"]
                    if any(cat == c for _, _, cat, _ in avail_amr)]
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 1], hspace=0.45, wspace=0.32)
    seasons = sorted(md_k[season_col].astype(str).unique()) if season_col else ["All"]
    s_pal = get_group_colors(seasons, PALETTE_SEASON)
    for ci, cname in enumerate(cats_to_show[:4]):
        ax_b = fig.add_subplot(gs_b[ci // 2, ci % 2])
        klist = [k for k, _, cat, _ in avail_amr if cat == cname]
        tot_cpm = ko_cpm.loc[klist].sum(axis=0)
        df_b = pd.DataFrame({
            "CPM": tot_cpm.values,
            "Season": md_k[season_col].astype(str).values if season_col else "All",
            "Habitat": md_k[habitat_col].astype(str).values if habitat_col else "All",
        })
        x_col = "Habitat" if habitat_col else "Season"
        sns.boxplot(data=df_b, x=x_col, y="CPM", hue="Season" if season_col else None, palette=s_pal, width=0.55, fliersize=0, ax=ax_b)
        ax_b.set_title(f"{'b  ' if ci==0 else ''}{cname}", loc="left" if ci == 0 else "center", fontsize=8.8, fontweight="bold")
        ax_b.set_xlabel("")
        ax_b.set_ylabel("CPM" if ci % 2 == 0 else "", fontsize=8)
        ax_b.tick_params(labelsize=7.8)
        if ci == 1 and ax_b.get_legend():
            ax_b.legend(fontsize=7, frameon=False)
        elif ax_b.get_legend():
            ax_b.get_legend().remove()
        sns.despine(ax=ax_b)

    # Panel c: Top 15 Discriminating AMR & Co-Selection KOs Heatmap
    ax_c = fig.add_subplot(gs[1, :])
    scored = []
    for k, g, cat, _ in avail_amr:
        p_s = 1.0
        p_h = 1.0
        if season_col and md_k[season_col].nunique() >= 2:
            sv = sorted(md_k[season_col].astype(str).unique())
            p_s = mannwhitneyu(ko_cpm.loc[k, md_k[season_col].astype(str) == sv[0]],
                               ko_cpm.loc[k, md_k[season_col].astype(str) == sv[1]]).pvalue
        if habitat_col and md_k[habitat_col].nunique() >= 2:
            hv = sorted(md_k[habitat_col].astype(str).unique())
            p_h = mannwhitneyu(ko_cpm.loc[k, md_k[habitat_col].astype(str) == hv[0]],
                               ko_cpm.loc[k, md_k[habitat_col].astype(str) == hv[1]]).pvalue
        scored.append((min(p_s, p_h), k, g, cat, p_s, p_h))
        stat_rows.append({"Type": "Curated_KO", "Feature": f"{k} ({g})", "Mean_CPM": round(float(ko_cpm.loc[k].mean()), 2), "AST_Pct_R": np.nan, "Spearman_rho": round(p_h, 5), "P_value": round(p_s, 5)})

    top15 = sorted(scored, key=lambda x: x[0])[:15]
    sort_cols = [c for c in [habitat_col, season_col, label_col] if c and c in md_k.columns]
    ordered_ids = md_k.sort_values(sort_cols).index.tolist() if sort_cols else k_cols
    mat = np.log10(ko_cpm.loc[[x[1] for x in top15], ordered_ids] + 1.0)
    mat_z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, 1), axis=0)
    col_lbls = [str(md_k.loc[s, label_col]) if (label_col and label_col in md_k.columns) else str(s) for s in ordered_ids]

    sns.heatmap(
        mat_z.values, ax=ax_c, cmap="RdYlBu_r", center=0,
        xticklabels=col_lbls, yticklabels=[f"{x[1]} | {x[2]} ({x[3]})" for x in top15],
        cbar_kws={"label": "Row Z-score of log₁₀(CPM + 1)", "shrink": 0.75},
        linewidths=0.4, linecolor="white"
    )
    ax_c.set_xticklabels(ax_c.get_xticklabels(), rotation=45, ha="right", fontsize=8.5, fontweight="bold")
    ax_c.set_yticklabels(ax_c.get_yticklabels(), fontsize=8.2)
    ax_c.set_title("c  Top 15 discriminating AMR & co-selection KOs across libraries", loc="left", fontsize=10.5, fontweight="bold")

    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig6",
        "title": "Figure 6: Curated Resistome & Phenotypic AST Alignment",
        "filename": "Fig6_PICRUSt2_Resistome_AST_Alignment",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.DataFrame(stat_rows),
    }


def generate_fig7_phenotypic_ast(ast_df, dpi=300):
    if ast_df is None or len(ast_df) == 0:
        return None
    drug_cols, hab_col, sea_col, org_col = detect_ast_columns(ast_df)
    if not drug_cols:
        return None

    res_bin = pd.DataFrame({d: is_resistant_series(ast_df[d]).astype(int) for d in drug_cols}, index=ast_df.index)
    drug_order = res_bin.mean(axis=0).sort_values(ascending=True).index.tolist()

    # Build strata for Panel a: All Isolates + Habitat x Season
    strata = [(f"All Isolates\n(n = {len(ast_df)})", ast_df.index)]
    if hab_col and sea_col:
        for s in sorted(ast_df[sea_col].dropna().astype(str).unique()):
            for h in sorted(ast_df[hab_col].dropna().astype(str).unique()):
                idx = ast_df.index[(ast_df[sea_col].astype(str) == s) & (ast_df[hab_col].astype(str) == h)]
                if len(idx) > 0:
                    strata.append((f"{h} ({s})\n(n = {len(idx)})", idx))
    elif sea_col:
        for s in sorted(ast_df[sea_col].dropna().astype(str).unique()):
            idx = ast_df.index[ast_df[sea_col].astype(str) == s]
            strata.append((f"{s}\n(n = {len(idx)})", idx))

    has_panel_b = bool(org_col and ast_df[org_col].nunique() >= 2)
    fig = plt.figure(figsize=(13.4, 9.6 if has_panel_b else 5.4))
    gs = gridspec.GridSpec(2 if has_panel_b else 1, 1, height_ratios=[1.05, 1.0] if has_panel_b else [1.0], hspace=0.46)

    # Panel a: Stacked R vs S bars
    gs_a = gridspec.GridSpecFromSubplotSpec(1, len(strata), subplot_spec=gs[0], wspace=0.08)
    stat_rows = []
    y = np.arange(len(drug_order))

    for si, (stitle, sidx) in enumerate(strata):
        ax = fig.add_subplot(gs_a[0, si])
        pct_r = res_bin.loc[sidx, drug_order].mean(axis=0).values * 100.0
        pct_s = 100.0 - pct_r
        ax.barh(y, pct_r, color="#D62728", height=0.76, label="Resistant")
        ax.barh(y, pct_s, left=pct_r, color="#2CA02C", height=0.76, label="Sensitive")
        for yi, pr in enumerate(pct_r):
            stat_rows.append({"Stratum": stitle.replace("\n", " "), "Antibiotic": drug_order[yi], "N": len(sidx), "Resistant_Pct": round(float(pr), 2)})
            if pr >= 18.0:
                ax.text(min(pr / 2.0, 88.0), yi, f"{pr:.1f}%", va="center", ha="center", color="white", fontsize=7.2, fontweight="bold")
        ax.set_xlim(0, 100)
        ax.set_yticks(y)
        if si == 0:
            ax.set_yticklabels(drug_order, fontsize=8.8, fontweight="bold")
            ax.text(-0.35, 1.19, f"a  Antimicrobial susceptibility across strata (n = {len(ast_df)} isolates)", transform=ax.transAxes, fontsize=10.5, fontweight="bold")
        else:
            ax.set_yticklabels([])
        ax.set_title(stitle, fontsize=8.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", facecolor="#EEF2F6", edgecolor="#CBD5E1"))
        ax.tick_params(axis="x", labelsize=7.5)
        if si == len(strata) // 2:
            ax.set_xlabel("Isolate proportion (%)", fontsize=9, fontweight="bold")
        if si == len(strata) - 1:
            ax.legend(loc="lower right", fontsize=8, frameon=True)
        sns.despine(ax=ax)

    # Panel b: Genus/Organism-stratified Water vs Sediment resistance
    if has_panel_b:
        orgs = ast_df[org_col].dropna().astype(str).value_counts().head(4).index.tolist()
        gs_b = gridspec.GridSpecFromSubplotSpec(1, len(orgs), subplot_spec=gs[1], wspace=0.08)
        habs = sorted(ast_df[hab_col].dropna().astype(str).unique()) if hab_col else ["All"]
        h_pal = get_group_colors(habs, PALETTE_HABITAT)

        for oi, oname in enumerate(orgs):
            ax = fig.add_subplot(gs_b[0, oi])
            sub_o = ast_df[ast_df[org_col].astype(str) == oname]
            bar_h = 0.36 if len(habs) >= 2 else 0.65
            for hi, hname in enumerate(habs[:2]):
                idx_oh = sub_o.index[sub_o[hab_col].astype(str) == hname] if hab_col else sub_o.index
                if len(idx_oh) == 0:
                    continue
                pr = res_bin.loc[idx_oh, drug_order].mean(axis=0).values * 100.0
                offset = (0.18 if hi == 0 else -0.18) if len(habs) >= 2 else 0.0
                ax.barh(y + offset, pr, height=bar_h, color=h_pal[hname], label=hname)
                for yi, val in enumerate(pr):
                    if val >= 8.0:
                        ax.text(min(val + 2.0, 92.0), yi + offset, f"{val:.0f}%", va="center", ha="left", fontsize=6.5, fontweight="bold")
            ax.set_xlim(0, 108)
            ax.set_yticks(y)
            if oi == 0:
                ax.set_yticklabels(drug_order, fontsize=8.8, fontweight="bold")
                ax.text(-0.35, 1.19, "b  Organism-stratified resistance profiles by habitat", transform=ax.transAxes, fontsize=10.5, fontweight="bold")
            else:
                ax.set_yticklabels([])
            ax.set_title(f"{oname}\n(n = {len(sub_o)})", fontsize=8.5, fontweight="bold", fontstyle="italic",
                         bbox=dict(boxstyle="round,pad=0.25", facecolor="#EEF2F6", edgecolor="#CBD5E1"))
            ax.tick_params(axis="x", labelsize=7.5)
            if oi == len(orgs) // 2:
                ax.set_xlabel("Resistant isolates (%)", fontsize=9, fontweight="bold")
            if oi == len(orgs) - 1 and len(habs) >= 2:
                ax.legend(title=hab_col, loc="lower right", fontsize=8, frameon=True)
            sns.despine(ax=ax)

    png_b, pdf_b = save_fig_outputs(fig, dpi=dpi)
    return {
        "id": "fig7",
        "title": "Figure 7: Phenotypic Antimicrobial Susceptibility Profiles",
        "filename": "Fig7_Phenotypic_AST_Profiles",
        "png": png_b,
        "pdf": pdf_b,
        "stats_df": pd.DataFrame(stat_rows),
    }


# ==============================================================================
# MASTER PIPELINE ORCHESTRATOR
# ==============================================================================
def run_full_pipeline(files_dict, options=None):
    """
    files_dict keys (all optional, each is (filename, bytes)):
      - metadata
      - asv_table
      - taxonomy
      - picrust_pathways
      - picrust_ko
      - ast_table
    options dict:
      - dpi (int, default 300)
      - min_prev (int, default 2)
      - top_n_taxa (int, default 10)
      - season_col / habitat_col / env_cols overrides
    """
    options = options or {}
    dpi = int(options.get("dpi", 300))
    min_prev = int(options.get("min_prev", 2))
    top_n = int(options.get("top_n_taxa", 10))

    md = None
    schema = None
    if "metadata" in files_dict and files_dict["metadata"]:
        fn, b = files_dict["metadata"]
        md = read_flexible_table(b, fn)
        schema = detect_metadata_schema(md)
        if options.get("season_col") and options["season_col"] in md.columns:
            schema["season_col"] = options["season_col"]
        if options.get("habitat_col") and options["habitat_col"] in md.columns:
            schema["habitat_col"] = options["habitat_col"]
        if options.get("env_cols"):
            valid_e = [c for c in options["env_cols"] if c in md.columns]
            if valid_e:
                schema["env_cols"] = valid_e

    asv_df = read_flexible_table(files_dict["asv_table"][1], files_dict["asv_table"][0], index_col=0) if files_dict.get("asv_table") else None
    tax_df = read_flexible_table(files_dict["taxonomy"][1], files_dict["taxonomy"][0], index_col=0) if files_dict.get("taxonomy") else None
    pwy_df = read_flexible_table(files_dict["picrust_pathways"][1], files_dict["picrust_pathways"][0], index_col=0) if files_dict.get("picrust_pathways") else None
    ko_df  = read_flexible_table(files_dict["picrust_ko"][1], files_dict["picrust_ko"][0], index_col=0) if files_dict.get("picrust_ko") else None
    ast_df = read_flexible_table(files_dict["ast_table"][1], files_dict["ast_table"][0]) if files_dict.get("ast_table") else None

    figures = []
    warnings_list = []

    if md is not None:
        try:
            f1 = generate_fig1_physicochemical(md, schema, dpi=dpi)
            if f1:
                figures.append(f1)
        except Exception as e:
            warnings_list.append(f"Figure 1 skipped: {e}")

    if md is not None and asv_df is not None:
        try:
            md_sub, counts, parsed_tax = prepare_16s_tables(md, schema, asv_df, tax_df, min_prev=min_prev)
            f2 = generate_fig2_taxonomy_and_pcoa(md_sub, schema, counts, parsed_tax, top_n=top_n, dpi=dpi)
            if f2:
                figures.append(f2)
            f3 = generate_fig3_differential_genera(md_sub, schema, counts, parsed_tax, dpi=dpi)
            if f3:
                figures.append(f3)
            f4 = generate_fig4_environmental_drivers(md_sub, schema, counts, parsed_tax, dpi=dpi)
            if f4:
                figures.append(f4)
        except Exception as e:
            warnings_list.append(f"16S Figures (2-4) error: {e}")

    if md is not None and (pwy_df is not None or ko_df is not None):
        try:
            f5 = generate_fig5_picrust2_biogeochem(md, schema, pwy_df=pwy_df, ko_df=ko_df, dpi=dpi)
            if f5:
                figures.append(f5)
        except Exception as e:
            warnings_list.append(f"Figure 5 error: {e}")

    if md is not None and ko_df is not None:
        try:
            f6 = generate_fig6_resistome_ast_alignment(md, schema, ko_df=ko_df, ast_df=ast_df, dpi=dpi)
            if f6:
                figures.append(f6)
        except Exception as e:
            warnings_list.append(f"Figure 6 error: {e}")

    if ast_df is not None:
        try:
            f7 = generate_fig7_phenotypic_ast(ast_df, dpi=dpi)
            if f7:
                figures.append(f7)
        except Exception as e:
            warnings_list.append(f"Figure 7 error: {e}")

    # Build master ZIP bundle containing all PNGs, PDFs, and Stats CSVs
    zip_buf = io.BytesIO()
    with zipfile.ZipFile(zip_buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for fig_item in figures:
            fn = fig_item["filename"]
            zf.writestr(f"PNG_{dpi}DPI/{fn}.png", fig_item["png"])
            zf.writestr(f"Vector_PDF/{fn}.pdf", fig_item["pdf"])
            if fig_item["stats_df"] is not None and not fig_item["stats_df"].empty:
                zf.writestr(f"Statistics_CSV/{fn}_Stats.csv", fig_item["stats_df"].to_csv(index=False))

    return {
        "figures": figures,
        "warnings": warnings_list,
        "schema": schema,
        "zip_bytes": zip_buf.getvalue(),
    }
