"""
Summarise the v1 vs v2 alignment output (one xlsx per gene) to answer:
  "Does v2 give different variants from v1, or just the same ones?"

For every gene and every v2 variant we take the BEST match across all v1
variants (max identity). High = v2 variant already existed in v1 (redundant).
Low = v2 variant is genuinely new / unique.

Usage:
    python v1_vs_v2_summary.py --in-dir Alignment --out-dir summary --unique-below 90
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SHEETS = {"nt": "Nt_Identity_Pct", "codon": "Codon_Identity_Pct"}


def load_gene(path):
    gene = os.path.splitext(os.path.basename(path))[0]
    out = {}
    for key, sheet in SHEETS.items():
        m = pd.read_excel(path, sheet_name=sheet, index_col=0)
        out[key] = m
    return gene, out


def summarise_gene(path):
    gene, mats = load_gene(path)
    rows = []
    nt, cod = mats["nt"], mats["codon"]
    for v2 in nt.columns:
        col_nt, col_cod = nt[v2], cod[v2]
        if col_nt.notna().sum() == 0:      # v2 variant failed for this gene
            rows.append(dict(Gene=gene, V2_Variant=v2))
            continue
        best_nt_v1 = col_nt.idxmax()
        best_cod_v1 = col_cod.idxmax()
        rows.append(dict(
            Gene=gene, V2_Variant=v2,
            Best_Nt_Pct=col_nt.max(), Mean_Nt_Pct=col_nt.mean(),
            Best_Nt_V1=best_nt_v1,
            Best_Codon_Pct=col_cod.max(), Mean_Codon_Pct=col_cod.mean(),
            Best_Codon_V1=best_cod_v1,
            N_V1_over_95_Nt=int((col_nt >= 95).sum()),
            Exact_Match_In_V1=bool((col_nt >= 100).any()),
        ))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir", default="Alignment")
    ap.add_argument("--out-dir", default="summary")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--unique-below", type=float, default=90.0,
                    help="v2 variant is called 'unique' if its best v1 match (nt %%) is below this")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    files = sorted(os.path.join(a.in_dir, f) for f in os.listdir(a.in_dir)
                   if f.endswith(".xlsx") and not f.startswith("."))
    print(f"{len(files)} gene files")
    with ProcessPoolExecutor(a.workers) as ex:
        df = pd.concat(ex.map(summarise_gene, files), ignore_index=True)

    df["Unique_In_V2"] = df["Best_Nt_Pct"] < a.unique_below
    df.to_csv(os.path.join(a.out_dir, "per_gene_per_v2variant.csv"), index=False)

    ok = df.dropna(subset=["Best_Nt_Pct"])

    # ---- per v2 variant summary (across genes) ----
    per_v2 = ok.groupby("V2_Variant").agg(
        Median_Best_Nt=("Best_Nt_Pct", "median"),
        Min_Best_Nt=("Best_Nt_Pct", "min"),
        Median_Best_Codon=("Best_Codon_Pct", "median"),
        Pct_Genes_Unique=("Unique_In_V2", lambda s: 100 * s.mean()),
        Pct_Genes_ExactInV1=("Exact_Match_In_V1", lambda s: 100 * s.mean()),
    ).round(2)
    per_v2.to_csv(os.path.join(a.out_dir, "per_v2variant_summary.csv"))

    # ---- per gene summary ----
    per_gene = ok.groupby("Gene").agg(
        Median_Best_Nt=("Best_Nt_Pct", "median"),
        Min_Best_Nt=("Best_Nt_Pct", "min"),
        N_Unique_V2=("Unique_In_V2", "sum"),
    ).round(2)
    per_gene.to_csv(os.path.join(a.out_dir, "per_gene_summary.csv"))

    # ---- headline numbers ----
    print("\n=== HEADLINE ===")
    print(f"v2 variant x gene pairs: {len(ok)}")
    print(f"Best-match nt identity to v1: median {ok.Best_Nt_Pct.median():.1f}%  "
          f"(5th pct {ok.Best_Nt_Pct.quantile(.05):.1f}%, min {ok.Best_Nt_Pct.min():.1f}%)")
    print(f"Best-match codon identity   : median {ok.Best_Codon_Pct.median():.1f}%")
    print(f"Exact copy of a v1 sequence : {100*ok.Exact_Match_In_V1.mean():.1f}% of pairs")
    print(f">=95% to some v1 variant    : {100*(ok.Best_Nt_Pct>=95).mean():.1f}%")
    print(f"Unique (<{a.unique_below:.0f}% to every v1) : {100*ok.Unique_In_V2.mean():.1f}%")

    # ---- plots ----
    # 1) heatmap: gene x v2 variant, best nt identity
    hm = ok.pivot(index="Gene", columns="V2_Variant", values="Best_Nt_Pct")
    hm = hm[sorted(hm.columns)]
    fig, ax = plt.subplots(figsize=(16, 14))
    im = ax.imshow(hm.values, aspect="auto", cmap="viridis_r", vmin=min(70, np.nanmin(hm.values)), vmax=100)
    ax.set_yticks(range(len(hm.index))); ax.set_yticklabels(hm.index, fontsize=6)
    ax.set_xticks(range(len(hm.columns)))
    ax.set_xticklabels([c.split("_")[0] for c in hm.columns], fontsize=7, rotation=90)
    ax.set_title("Best nt identity of each v2 variant to ANY v1 variant (%)\n"
                 "dark = v2 variant already existed in v1, light = new")
    fig.colorbar(im, label="best identity to v1 (%)")
    fig.tight_layout(); fig.savefig(os.path.join(a.out_dir, "heatmap_best_identity.png"), dpi=150); plt.close(fig)

    # 2) histogram, nt + codon
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(ok.Best_Nt_Pct, bins=60, alpha=.7, label="nucleotide")
    ax.hist(ok.Best_Codon_Pct, bins=60, alpha=.7, label="codon")
    ax.axvline(a.unique_below, color="red", ls="--", label=f"unique cutoff {a.unique_below:.0f}%")
    ax.set_xlabel("best identity to closest v1 variant (%)"); ax.set_ylabel("# (gene, v2 variant) pairs")
    ax.set_title("How close is each v2 variant to its nearest v1 variant?"); ax.legend()
    fig.tight_layout(); fig.savefig(os.path.join(a.out_dir, "hist_best_identity.png"), dpi=150); plt.close(fig)

    # 3) boxplot per v2 variant
    order = list(per_v2.sort_values("Median_Best_Nt").index)
    fig, ax = plt.subplots(figsize=(14, 6))
    ax.boxplot([ok.loc[ok.V2_Variant == v, "Best_Nt_Pct"] for v in order], showfliers=False)
    ax.set_xticklabels([v.split("_")[0] for v in order], rotation=90, fontsize=7)
    ax.axhline(a.unique_below, color="red", ls="--")
    ax.set_ylabel("best nt identity to v1 (%)"); ax.set_xlabel("v2 variant (sorted by median)")
    ax.set_title("Per v2 variant: spread of best-match identity across genes")
    fig.tight_layout(); fig.savefig(os.path.join(a.out_dir, "box_per_v2variant.png"), dpi=150); plt.close(fig)

    print(f"\nSaved CSVs + PNGs in '{a.out_dir}/'")


if __name__ == "__main__":
    main()
