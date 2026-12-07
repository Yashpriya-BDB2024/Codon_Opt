"""
Lead's 3rd ask: "if v2 variants are unique, assess them based on their properties".

Uses the two grid files (Results sheet, property columns only - no sequences are read)
plus summary/per_gene_per_v2variant.csv from v1_vs_v2_summary.py (which already knows,
for every gene x v2 variant, the closest v1 variant and the Similar/Distinct call).

Outputs (in --out-dir):
  v2_failure_summary.csv      pass/fail by v2 parameter block and by failure reason
  v2_genes_no_valid.csv       genes where v2 produced NO valid sequence, and why
  properties_by_call.csv      v2 properties for Redundant / Similar / Distinct pairs
  delta_vs_closest_v1.csv     v2 property minus closest-v1 property, per pair
  tradeoff_identity_vs_CAI.png    does being different from v1 cost CAI?
  property_deltas_vs_closest_v1.png   are the new variants better or worse than the v1 variant they replace?

Usage
    python property_assessment.py --v1 outputs/cho_grid.xlsx --v2 outputs/cho_grid_v2.xlsx
(v1 is slow to read - it is the big file - but only property columns are parsed.)
"""
import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DROP = {"Optimized DNA Sequence", "Selected Restriction Sites", "Selected Splice Sites"}
PROPS = ["CAI", "GC% global", "Splice sites remaining", "5' unpaired %", "Worst 40nt dG", "5' Tm (30nt)"]
# +1: higher is better, -1: lower is better, 0: no universal direction (judge against your acceptance range)
DIRECTION = {"CAI": +1, "Splice sites remaining": -1, "5' unpaired %": +1}
CALLS = ["Redundant", "Similar", "Distinct"]
CALL_COL = {"Redundant": "#c0392b", "Similar": "#d4ac0d", "Distinct": "#2e86c1"}


def norm_gene(n):
    return re.sub(r'[\\/*?:"<>|]', "_", str(n)).strip()


def load(path):
    df = pd.read_excel(path, sheet_name="Results", usecols=lambda c: c not in DROP)
    df["Gene"] = df["Name"].map(norm_gene)
    df["Variant"] = df["Variant"].astype(str)
    return df


def reason(status):
    s = str(status)
    if s == "OK":
        return "OK"
    if s.startswith("Constraints not met"):
        return "Constraints not met (sequence exists)"
    m = re.search(r"solving (?:of all|(\w+))", s)
    if "solving of all constraints" in s:
        return "FAILED: some constraints unsolved at end"
    m = re.search(r"solving (\w+)", s)
    return "FAILED: " + (m.group(1) if m else "other")


def block(df):
    return df["codon_method"].astype(str) + " | gc_min " + df["gc_min"].astype(str)


def failure_tables(v2, out):
    v2 = v2.copy()
    v2["Reason"] = v2["Status"].map(reason)
    v2["Block"] = block(v2)
    t = pd.crosstab(v2["Block"], v2["Reason"])
    t["Total"] = t.sum(axis=1)
    t["Pct_OK"] = (100 * t["OK"] / t["Total"]).round(1)
    t.to_csv(os.path.join(out, "v2_failure_summary.csv"))
    print("\nv2 pass/fail by parameter block:\n", t.to_string())

    g = pd.crosstab(v2["Gene"], v2["Reason"])
    g = g[g.get("OK", 0) == 0]
    g.to_csv(os.path.join(out, "v2_genes_no_valid.csv"))
    print(f"\ngenes with NO valid v2 sequence: {len(g)}")
    if len(g):
        print(g.to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v1", default="outputs/cho_grid.xlsx")
    ap.add_argument("--v2", default="outputs/cho_grid_v2.xlsx")
    ap.add_argument("--best-csv", default="summary/per_gene_per_v2variant.csv")
    ap.add_argument("--out-dir", default="properties")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    print("reading v2 properties...")
    v2 = load(a.v2)
    failure_tables(v2, a.out_dir)

    best = pd.read_csv(a.best_csv)
    best["Gene"] = best["Gene"].map(norm_gene)
    p2 = [p for p in PROPS if p in v2.columns]
    v2ok = v2[v2.Status == "OK"][["Gene", "Variant", "codon_method", "gc_min", "gc_max", "kmer"] + p2]
    m = best.merge(v2ok, left_on=["Gene", "V2_Variant"], right_on=["Gene", "Variant"], how="left")
    miss = m["codon_method"].isna().sum()
    if miss:
        print(f"WARNING: {miss} pairs in the summary CSV were not found in the v2 grid (gene-name mismatch?)")
    m = m.dropna(subset=["codon_method"])

    # ---- v2 properties by call ----
    cols = [c for c in ["Nt_Call"] if c in m.columns]
    by = m.groupby("Nt_Call")[p2 + ["Best_Nt_Pct"]].agg(["median", "min", "max"]).round(3)
    by.to_csv(os.path.join(a.out_dir, "properties_by_call.csv"))
    print("\nv2 properties by Similar/Distinct call (median):\n",
          m.groupby("Nt_Call")[p2].median().round(2).T.to_string())

    # ---- plot A: identity vs CAI (the trade-off) ----
    if "CAI" in m.columns:
        fig, ax = plt.subplots(figsize=(8.5, 6))
        for cm, col in zip(sorted(m.codon_method.unique()), ["#e67e22", "#2e86c1", "#8e44ad"]):
            s = m[m.codon_method == cm]
            ax.scatter(s.Best_Nt_Pct, s.CAI, s=10, alpha=.6, color=col, edgecolor="none", label=f"{cm} (n={len(s)})")
        for thr, c in [(90, "#d4ac0d")]:
            ax.axvline(thr, color=c, ls="--", lw=1)
        ax.set_xlabel("nt identity to the CLOSEST v1 variant (%)   ← more different   |   more similar →")
        ax.set_ylabel("CAI of the v2 variant")
        ax.set_title(f"Does being different from v1 cost CAI?   (r = {np.corrcoef(m.Best_Nt_Pct, m.CAI)[0, 1]:.2f})")
        ax.legend(frameon=False)
        fig.tight_layout(); fig.savefig(os.path.join(a.out_dir, "tradeoff_identity_vs_CAI.png"), dpi=150); plt.close(fig)

    # ---- paired deltas vs closest v1 ----
    if not os.path.exists(a.v1):
        print("v1 file not found - skipping paired comparison"); return
    print("\nreading v1 properties (large file, please wait)...")
    v1 = load(a.v1)
    p1 = [p for p in p2 if p in v1.columns]
    v1ok = v1[v1.Status == "OK"][["Gene", "Variant"] + p1].rename(columns={p: p + "__v1" for p in p1})
    d = m.merge(v1ok, left_on=["Gene", "Best_Nt_V1"], right_on=["Gene", "Variant"], how="left", suffixes=("", "_v1"))
    for p in p1:
        d[f"Δ {p}"] = d[p] - d[p + "__v1"]
    d.to_csv(os.path.join(a.out_dir, "delta_vs_closest_v1.csv"), index=False)

    present = [c for c in CALLS if (d.Nt_Call == c).any()]
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.5))
    rng = np.random.default_rng(0)
    for ax, p in zip(axs.ravel(), p1):
        vals = [d.loc[d.Nt_Call == c, f"Δ {p}"].dropna() for c in present]
        for i, (c, v) in enumerate(zip(present, vals)):
            ax.scatter(i + rng.uniform(-.28, .28, len(v)), v, s=7, alpha=.5, color=CALL_COL[c], edgecolor="none")
            ax.hlines(v.median(), i - .35, i + .35, color="k", lw=2)
        ax.axhline(0, color="grey", lw=.8, ls="--")
        ax.set_xticks(range(len(present)))
        ax.set_xticklabels([f"{c}\n(n={len(v)})" for c, v in zip(present, vals)])
        dr = DIRECTION.get(p, 0)
        tag = {1: "  (↑ better)", -1: "  (↓ better)", 0: ""}[dr]
        if dr:
            txt = "\n".join(f"{c}: v2 better in {100 * ((v * dr) > 0).mean():.0f}%, "
                            f"worse in {100 * ((v * dr) < 0).mean():.0f}%" for c, v in zip(present, vals))
            ax.text(.02, .02, txt, transform=ax.transAxes, fontsize=7.5, va="bottom")
        ax.set_title(f"Δ {p}{tag}", fontsize=10)
    for ax in axs.ravel()[len(p1):]:
        ax.axis("off")
    fig.suptitle("v2 variant minus the closest v1 variant (0 = same as what v1 already gave; black bar = median)",
                 fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(a.out_dir, "property_deltas_vs_closest_v1.png"), dpi=150); plt.close(fig)
    print(f"\noutputs in '{a.out_dir}/'")


if __name__ == "__main__":
    main()
