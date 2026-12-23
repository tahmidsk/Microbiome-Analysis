#!/usr/bin/env python3
"""
Standalone Command-Line Figure Generator (Zero Streamlit / Zero Browser Needed).
Examples:
  python3 run_figures_cli.py --demo --out_dir ./output_figures
  python3 run_figures_cli.py --metadata meta.csv --asv asv.csv --ko ko.tsv.gz --pathways pwy.tsv.gz --ast ast.csv --out_dir ./output_figures
"""

import os
import argparse
import figure_engine as fe

APP_DIR = os.path.dirname(os.path.abspath(__file__))
SAMPLE_DIR = os.path.join(APP_DIR, "sample_data")


def main():
    ap = argparse.ArgumentParser(description="Generate 300/600-DPI PNG + Vector PDF Figures directly from CSV/TSV files without Streamlit.")
    ap.add_argument("--demo", action="store_true", help="Run on bundled synthetic sample_data/")
    ap.add_argument("--metadata", help="Path to sample metadata CSV/TSV")
    ap.add_argument("--asv", help="Path to ASV/feature count CSV/TSV")
    ap.add_argument("--taxonomy", help="Optional path to taxonomy TSV/CSV")
    ap.add_argument("--pathways", help="Optional path to PICRUSt2 MetaCyc pathways TSV/CSV(.gz)")
    ap.add_argument("--ko", help="Optional path to PICRUSt2 KO TSV/CSV(.gz)")
    ap.add_argument("--ast", help="Optional path to isolate AST CSV/TSV")
    ap.add_argument("--dpi", type=int, default=300, help="Export DPI (default: 300)")
    ap.add_argument("--out_dir", default="./generated_figures", help="Output folder")
    args = ap.parse_args()

    files_dict = {}
    if args.demo:
        files_dict = {
            "metadata": ("sample_metadata.csv", open(os.path.join(SAMPLE_DIR, "sample_metadata.csv"), "rb").read()),
            "asv_table": ("asv_counts_with_taxonomy.csv", open(os.path.join(SAMPLE_DIR, "asv_counts_with_taxonomy.csv"), "rb").read()),
            "picrust_pathways": ("picrust2_pathways.tsv.gz", open(os.path.join(SAMPLE_DIR, "picrust2_pathways.tsv.gz"), "rb").read()),
            "picrust_ko": ("picrust2_ko.tsv.gz", open(os.path.join(SAMPLE_DIR, "picrust2_ko.tsv.gz"), "rb").read()),
            "ast_table": ("isolate_ast_profiles.csv", open(os.path.join(SAMPLE_DIR, "isolate_ast_profiles.csv"), "rb").read()),
        }
    else:
        for key, path in [("metadata", args.metadata), ("asv_table", args.asv), ("taxonomy", args.taxonomy),
                          ("picrust_pathways", args.pathways), ("picrust_ko", args.ko), ("ast_table", args.ast)]:
            if path:
                files_dict[key] = (os.path.basename(path), open(path, "rb").read())

    if not files_dict:
        ap.error("Provide --demo or at least --metadata / --ast.")

    os.makedirs(args.out_dir, exist_ok=True)
    res = fe.run_full_pipeline(files_dict, options={"dpi": args.dpi})
    for fig in res["figures"]:
        fn = fig["filename"]
        open(os.path.join(args.out_dir, f"{fn}.png"), "wb").write(fig["png"])
        open(os.path.join(args.out_dir, f"{fn}.pdf"), "wb").write(fig["pdf"])
        if fig["stats_df"] is not None and not fig["stats_df"].empty:
            fig["stats_df"].to_csv(os.path.join(args.out_dir, f"{fn}_Stats.csv"), index=False)
        print(f"Saved {fn}.png + .pdf")
    open(os.path.join(args.out_dir, "All_Figures_and_Stats.zip"), "wb").write(res["zip_bytes"])
    print(f"Done! {len(res['figures'])} figures written to {os.path.abspath(args.out_dir)}")


if __name__ == "__main__":
    main()
