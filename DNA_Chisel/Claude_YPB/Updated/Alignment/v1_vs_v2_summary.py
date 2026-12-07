"""
Summarise the v1 vs v2 alignment output (one xlsx per gene).

Question answered: "Is v2 giving different optimized variants than v1?"

For every gene x v2 variant we take the BEST match among all v1 variants
(max identity) and classify it:

    Redundant : best identity >= --redundant-*   (v2 basically re-made a v1 variant)
    Similar   : best identity >= --similar-*     (related, but not the same)
    Distinct  : below that                       (genuinely new -> assess by properties)

Nucleotide and codon identity have their own cutoffs because they are on
different scales (one differing nt makes the whole codon "different").
The call used in the plots is the NUCLEOTIDE one; codon values are reported alongside.

Genes / variants with no valid sequence (Status != OK) are blank in the
inputs; they are dropped from every statistic and plot here.

Usage (first run reads all xlsx, ~2 min; later runs reuse the CSV and take seconds):
    python v1_vs_v2_summary.py --in-dir Alignment --out-dir summary
    python v1_vs_v2_summary.py --out-dir summary --reuse-csv --redundant-nt 97 --similar-nt 92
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
COLORS = {"Redundant": "#c0392b", "Similar": "#f1c40f", "Distinct": "#2e86c1"}
CATS = ["Redundant", "Similar", "Distinct"]


# ----------------------------------------------------------------- reading
def summarise_gene(path):
    gene = os.path.splitext(os.path.basename(path))[0]
    nt = pd.read_excel(path, sheet_name=SHEETS["nt"], index_col=0)
    cod = pd.read_excel(path, sheet_name=SHEETS["codon"], index_col=0)
    rows = []
    for v2 in nt.columns:
        c_nt, c_cod = nt[v2], cod[v2]
        if c_nt.notna().sum() == 0:  # v2 variant failed for this gene -> skip
            continue
        rows.append(dict(
            Gene=gene, V2_Variant=v2,
            Best_Nt_Pct=c_nt.max(), Best_Nt_V1=c_nt.idxmax(), Mean_Nt_Pct=c_nt.mean(),
            Best_Codon_Pct=c_cod.max(), Best_Codon_V1=c_cod.idxmax(), Mean_Codon_Pct=c_cod.mean(),
            Exact_Match_In_V1=bool((c_nt >= 100).any()),
        ))
    return pd.DataFrame(rows)


def classify(series, redundant, similar):
    return pd.cut(series, [-np.inf, similar, redundant, np.inf], right=False,
                  labels=["Distinct", "Similar", "Redundant"]).astype(str)


def family(v):
    return "codon-matched" if "codonmatch" in v.lower() else "no codon matching"


# ----------------------------------------------------------------- plots
def block_of(v):
    cm, gm = "codonmatch" in v.lower(), "gcmin" in v.lower()
    return {(False, False): "baseline\n(no codon-match, no gcmin)", (False, True): "gcmin only",
            (True, False): "codon-match only", (True, True): "codon-match + gcmin"}[(cm, gm)]


def plot_overview(ok, a):
    """ONE plot: every dot = one gene's best match to v1 for that v2 variant (raw, no medians)."""
    ok = ok.copy()
    ok["Block"] = ok.V2_Variant.map(block_of)
    variants = sorted(ok.V2_Variant.unique())
    xpos = {v: i for i, v in enumerate(variants)}
    palette = ["#e59866", "#58d68d", "#5dade2", "#af7ac5"]
    blocks = list(dict.fromkeys(block_of(v) for v in variants))
    col = dict(zip(blocks, palette))
    lo = ok.Best_Nt_Pct.min() - 1
    fig, ax = plt.subplots(figsize=(15, 6))
    ax.axhspan(a.redundant_nt, 100, color=COLORS["Redundant"], alpha=.12)
    ax.axhspan(a.similar_nt, a.redundant_nt, color=COLORS["Similar"], alpha=.15)
    ax.axhspan(lo, a.similar_nt, color=COLORS["Distinct"], alpha=.07)
    rng = np.random.default_rng(0)
    for b in blocks:
        sub = ok[ok.Block == b]
        ax.scatter(sub.V2_Variant.map(xpos) + rng.uniform(-.3, .3, len(sub)), sub.Best_Nt_Pct,
                   s=9, color=col[b], alpha=.75, edgecolor="none")
    # block separators + labels with the numbers that matter
    edges = [xpos[v] for v in variants if block_of(v) != block_of(variants[max(xpos[v] - 1, 0)])] + [len(variants)]
    edges = [0] + [e for e in edges if e > 0]
    for e in edges[1:-1]:
        ax.axvline(e - .5, color="k", lw=.6, ls=":")
    for s_, e_ in zip(edges[:-1], edges[1:]):
        b = block_of(variants[s_]); sub = ok[ok.Block == b]
        ax.text((s_ + e_ - 1) / 2, 100.4 if a.redundant_nt < 100 else 99,
                f"{b}\n{(sub.Best_Nt_Pct >= a.similar_nt).mean() * 100:.0f}% of pairs ≥{a.similar_nt}%",
                ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_ylim(lo, 100); ax.set_xlim(-.7, len(variants) - .3)
    ax.set_xticks(range(len(variants))); ax.set_xticklabels([v.split("_")[0] for v in variants], rotation=90, fontsize=7)
    ax.text(len(variants) - .4, a.redundant_nt + .3, "REDUNDANT", ha="right", fontsize=8, color=COLORS["Redundant"])
    ax.text(len(variants) - .4, a.similar_nt + .3, "SIMILAR", ha="right", fontsize=8, color="#b7950b")
    ax.text(len(variants) - .4, lo + .3, "DISTINCT", ha="right", fontsize=8, color=COLORS["Distinct"])
    ax.set_ylabel("nt identity to the CLOSEST v1 variant (%)")
    ax.set_xlabel("v2 variant   (each dot = one gene)")
    ax.set_title("Are v2 variants different from v1?  Lower = more different from anything v1 produced", pad=48)
    fig.tight_layout(); fig.savefig(f"{a.out_dir}/overview_v2_vs_v1.png", dpi=150); plt.close(fig)


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir", default="Alignment")
    ap.add_argument("--out-dir", default="summary")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--reuse-csv", action="store_true", help="skip reading xlsx, reuse per_gene_per_v2variant.csv")
    ap.add_argument("--redundant-nt", type=float, default=95)
    ap.add_argument("--similar-nt", type=float, default=90)
    ap.add_argument("--redundant-codon", type=float, default=85)
    ap.add_argument("--similar-codon", type=float, default=75)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    csv = os.path.join(a.out_dir, "per_gene_per_v2variant.csv")

    if a.reuse_csv and os.path.exists(csv):
        ok = pd.read_csv(csv)
    else:
        files = sorted(os.path.join(a.in_dir, f) for f in os.listdir(a.in_dir)
                       if f.endswith(".xlsx") and not f.startswith("."))
        print(f"{len(files)} gene files")
        with ProcessPoolExecutor(a.workers) as ex:
            ok = pd.concat(ex.map(summarise_gene, files), ignore_index=True)
    ok = ok.dropna(subset=["Best_Nt_Pct"]).copy()

    ok["Nt_Call"] = classify(ok.Best_Nt_Pct, a.redundant_nt, a.similar_nt)
    ok["Codon_Call"] = classify(ok.Best_Codon_Pct, a.redundant_codon, a.similar_codon)
    ok.to_csv(csv, index=False)

    per_v2 = ok.groupby("V2_Variant").agg(
        N_Genes=("Gene", "count"),
        Median_Best_Nt=("Best_Nt_Pct", "median"), Max_Best_Nt=("Best_Nt_Pct", "max"),
        Median_Best_Codon=("Best_Codon_Pct", "median"),
        Pct_Redundant=("Nt_Call", lambda s: 100 * (s == "Redundant").mean()),
        Pct_Similar=("Nt_Call", lambda s: 100 * (s == "Similar").mean()),
        Pct_Distinct=("Nt_Call", lambda s: 100 * (s == "Distinct").mean()),
    ).round(2)
    per_v2.to_csv(os.path.join(a.out_dir, "per_v2variant_summary.csv"))
    ok.groupby("Gene").agg(
        N_V2_Valid=("V2_Variant", "count"),
        Median_Best_Nt=("Best_Nt_Pct", "median"), Max_Best_Nt=("Best_Nt_Pct", "max"),
        N_Distinct=("Nt_Call", lambda s: int((s == "Distinct").sum())),
    ).round(2).to_csv(os.path.join(a.out_dir, "per_gene_summary.csv"))

    print("\n=== HEADLINE (valid gene x v2 pairs only) ===")
    print(f"pairs: {len(ok)} | genes: {ok.Gene.nunique()} | v2 variants: {ok.V2_Variant.nunique()}")
    print(f"best nt identity   median {ok.Best_Nt_Pct.median():.1f}%  max {ok.Best_Nt_Pct.max():.1f}%")
    print(f"best codon identity median {ok.Best_Codon_Pct.median():.1f}%  max {ok.Best_Codon_Pct.max():.1f}%")
    print(f"exact copies of a v1 seq: {100 * ok.Exact_Match_In_V1.mean():.1f}%")
    print("nt call   :", (ok.Nt_Call.value_counts(normalize=True).reindex(CATS).fillna(0) * 100).round(1).to_dict())
    print("codon call:", (ok.Codon_Call.value_counts(normalize=True).reindex(CATS).fillna(0) * 100).round(1).to_dict())

    ok["Block"] = ok.V2_Variant.map(block_of)
    blk = ok.groupby("Block").agg(
        Pairs=("Gene", "count"), Genes=("Gene", "nunique"),
        Nt_Min=("Best_Nt_Pct", "min"), Nt_Median=("Best_Nt_Pct", "median"), Nt_Max=("Best_Nt_Pct", "max"),
        Codon_Min=("Best_Codon_Pct", "min"), Codon_Median=("Best_Codon_Pct", "median"), Codon_Max=("Best_Codon_Pct", "max"),
        Pct_Similar=("Nt_Call", lambda s: 100 * (s == "Similar").mean()),
        Pct_Distinct=("Nt_Call", lambda s: 100 * (s == "Distinct").mean()),
    ).round(1)
    blk.index = [i.replace("\n", " ") for i in blk.index]
    blk.to_csv(os.path.join(a.out_dir, "per_block_summary.csv"))
    print("\nBy parameter block:\n", blk.to_string())

    plot_overview(ok, a)
    print(f"\nSaved CSVs + PNGs in '{a.out_dir}/'")


if __name__ == "__main__":
    main()
