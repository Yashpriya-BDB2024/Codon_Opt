"""
How does being different from v1 (nucleotide / codon identity) relate to every grid metric?

Intent of the whole alignment exercise: v2 only adds value if its sequences are different
from v1 AND those differences are not bought with worse metrics. So for every
(gene, v2 variant) pair we put the pair's identity on x and a grid metric on y.

Each pair is drawn TWICE at the same x:
    grey   = the closest v1 variant   (what v1 already gave us)
    colour = the v2 variant           (blue: use_best_codon, orange: match_codon_usage)
The nucleotide panel pairs each v2 variant with its closest v1 variant by nucleotide identity,
the codon panel with its closest v1 variant by codon identity.
Where the colours sit away from the grey at the same x, that is the metric cost/gain.
Lines are the median of the dots in identity bins (a guide, the dots are the raw data).

Inputs : the two grid files (Results sheet; property columns only) and
         summary/per_gene_per_v2variant.csv  (from v1_vs_v2_summary.py).
Outputs (in --out-dir):
    tradeoff/<metric>.png        one figure per metric: left nt identity, right codon identity
    tradeoff_summary.csv         Spearman rho of metric vs identity (per series), pooled and gene-centred
    metric_overview.csv          median / min / max of every metric: v1 (closest) vs v2 by codon method
    skipped_metrics.txt          metrics with no variation (e.g. all zero) - nothing to infer
    v2_failure_summary.csv, v2_genes_no_valid.csv   pass/fail picture of v2

Notes
  * Count-type metrics that grow with gene length are shown per kb.
  * Objective score is NOT length-normalised (it does not scale with length); read it with the
    gene-centred rho, and only compare it across v1/v2 if both used the same objective.
  * Spearman rho: -1..1, how steadily the metric moves with identity. "gene-centred" removes
    gene-to-gene differences (a long/GC-rich gene should not masquerade as an identity effect).

Usage
    python property_tradeoff.py --v1 outputs/cho_grid.xlsx --v2 outputs/cho_grid_v2.xlsx
"""
import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DROP = {"Selected Restriction Sites", "Selected Splice Sites"}
METRICS = ["Nucleotides changed", "% identity", "GC% global", "GC% min (50nt win)", "GC% max (50nt win)",
           "Longest homopolymer", "Repeated 10-mers", "CAI", "Codon-match score", "5' Tm (30nt)", "3' Tm (30nt)",
           "Forbidden motifs left", "Splice sites remaining", "5' unpaired %", "Worst 40nt dG",
           "Hairpins below cutoff", "Objective score"]
PER_KB = {"Nucleotides changed", "Repeated 10-mers", "Codon-match score", "Forbidden motifs left",
          "Splice sites remaining", "Hairpins below cutoff"}
V1_COL, V2_COLS = "#8c8c8c", {"use_best_codon": "#2e86c1", "match_codon_usage": "#e67e22"}
KINDS = {"nt": ("Best_Nt_V1", "Best_Nt_Pct", "nucleotide"),
         "codon": ("Best_Codon_V1", "Best_Codon_Pct", "codon")}


def norm_gene(n):
    return re.sub(r'[\\/*?:"<>|]', "_", str(n)).strip()


def safe(n):
    n = n.replace("%", "pct").replace("'", "")
    return re.sub(r"[^A-Za-z0-9._-]+", "_", n).strip("_")


def label(m):
    return m + (" (per kb)" if m in PER_KB else "")


def load(path, with_len=False):
    cols = lambda c: c not in DROP and (with_len or c != "Optimized DNA Sequence")
    df = pd.read_excel(path, sheet_name="Results", usecols=cols)
    df["Gene"] = df["Name"].map(norm_gene)
    df["Variant"] = df["Variant"].astype(str)
    return df


def reason(status):
    s = str(status)
    if s == "OK":
        return "OK"
    if s.startswith("Constraints not met"):
        return "Constraints not met (sequence exists)"
    if "solving of all constraints" in s:
        return "FAILED: some constraints unsolved at end"
    m = re.search(r"solving (\w+)", s)
    return "FAILED: " + (m.group(1) if m else "other")


def failure_tables(v2, out):
    v2 = v2.copy()
    v2["Reason"] = v2["Status"].map(reason)
    v2["Block"] = v2["codon_method"].astype(str) + " | gc_min " + v2["gc_min"].astype(str)
    t = pd.crosstab(v2["Block"], v2["Reason"])
    t["Total"] = t.sum(axis=1)
    t["Pct_OK"] = (100 * t["OK"] / t["Total"]).round(1)
    t.to_csv(os.path.join(out, "v2_failure_summary.csv"))
    print("\nv2 pass/fail by parameter block:\n", t.to_string())
    g = pd.crosstab(v2["Gene"], v2["Reason"])
    g = g[g.get("OK", 0) == 0]
    g.to_csv(os.path.join(out, "v2_genes_no_valid.csv"))
    print(f"\ngenes with NO valid v2 sequence: {len(g)}")


def spearman(x, y):
    if len(x) < 5 or x.nunique() < 2 or y.nunique() < 2:
        return np.nan
    return x.corr(y, method="spearman")


def gene_centred(df, xcol, ycol):
    x = df[xcol] - df.groupby("Gene")[xcol].transform("mean")
    y = df[ycol] - df.groupby("Gene")[ycol].transform("mean")
    return spearman(x, y)


def binned(x, y, edges, minn=15):
    idx = np.digitize(x, edges)
    xs, ys = [], []
    for b in range(1, len(edges) + 1):
        s = idx == b
        if s.sum() >= minn:
            xs.append(np.median(x[s])); ys.append(np.median(y[s]))
    return xs, ys


def pair_frame(best, v2, v1, kind, mets):
    v1col, xcol, _ = KINDS[kind]
    a = best[["Gene", "V2_Variant", v1col, xcol]].rename(columns={v1col: "V1_Variant", xcol: "Identity"})
    b = v2[["Gene", "Variant", "codon_method"] + mets].rename(columns={"Variant": "V2_Variant"})
    m = a.merge(b, on=["Gene", "V2_Variant"], how="inner")
    if v1 is not None:
        c = v1[["Gene", "Variant"] + [x for x in mets if x in v1.columns]].rename(columns={"Variant": "V1_Variant"})
        c = c.rename(columns={x: x + "__v1" for x in mets})
        c["_v1_found"] = True
        m = m.merge(c, on=["Gene", "V1_Variant"], how="left")
        m["_v1_found"] = m["_v1_found"].fillna(False).astype(bool)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v1", default="outputs/cho_grid.xlsx")
    ap.add_argument("--v2", default="outputs/cho_grid_v2.xlsx")
    ap.add_argument("--best-csv", default="summary/per_gene_per_v2variant.csv")
    ap.add_argument("--out-dir", default="properties")
    ap.add_argument("--include-runtime", action="store_true", help="also plot Runtime (s)")
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out_dir, "tradeoff"), exist_ok=True)

    print("reading v2...")
    v2 = load(a.v2, with_len=True)
    v2["_len"] = v2["Optimized DNA Sequence"].map(lambda s: len("".join(str(s).split())) if pd.notna(s) else np.nan)
    glen = v2.dropna(subset=["_len"]).groupby("Gene")["_len"].agg(lambda s: s.mode().iloc[0])  # same CDS length for v1 & v2
    v2 = v2.drop(columns=["Optimized DNA Sequence", "_len"])
    failure_tables(v2, a.out_dir)

    v1 = None
    if os.path.exists(a.v1):
        print("reading v1 (large file, please wait)...")
        v1 = load(a.v1)
    else:
        print("v1 file not found: plotting v2 only")

    mets = list(METRICS) + (["Runtime (s)"] if a.include_runtime else [])
    mets = [m for m in mets if m in v2.columns]
    for df in [d for d in (v1, v2) if d is not None]:
        df["_kb"] = df["Gene"].map(glen) / 1000
        for m in mets:
            if m in df.columns:
                df[m] = pd.to_numeric(df[m], errors="coerce")
                if m in PER_KB:
                    df[m] = df[m] / df["_kb"]
    v1ok = v1[v1.Status == "OK"] if v1 is not None else None
    v2ok = v2[v2.Status == "OK"]

    best = pd.read_csv(a.best_csv)
    best["Gene"] = best["Gene"].map(norm_gene)
    frames = {k: pair_frame(best, v2ok, v1ok, k, mets) for k in KINDS}
    n_missing = len(best) - len(frames["nt"])
    if n_missing:
        print(f"WARNING: {n_missing} summary pairs not found in the v2 grid (gene-name mismatch?)")
    if v1ok is not None:
        lost = int((~frames["nt"]["_v1_found"]).sum())
        if lost:
            print(f"WARNING: {lost} closest-v1 variants not found as OK in the v1 grid (v1 overlay missing for them)")

    skipped, rows, overview = [], [], []
    for m in mets:
        f = frames["nt"]
        vals = pd.concat([f[m], f.get(m + "__v1", pd.Series(dtype=float))]).dropna()
        if vals.nunique() <= 1:
            skipped.append(f"{m}: constant ({vals.iloc[0] if len(vals) else 'no data'}) in all plotted sequences")
            continue

        fig, axs = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
        for ax, kind in zip(axs, ["nt", "codon"]):
            d = frames[kind]
            edges = np.linspace(d["Identity"].min(), d["Identity"].max(), 9)
            have_v1 = (m + "__v1") in d.columns
            if have_v1:
                s = d.dropna(subset=[m + "__v1"])
                ax.scatter(s["Identity"], s[m + "__v1"], s=8, color=V1_COL, alpha=.35, edgecolor="none",
                           label=f"v1 closest variant (n={len(s)})", zorder=1)
                xs, ys = binned(s["Identity"].values, s[m + "__v1"].values, edges)
                ax.plot(xs, ys, color="#444444", lw=2, zorder=4)
            txt = []
            for cm, col in V2_COLS.items():
                s = d[d["codon_method"] == cm].dropna(subset=[m])
                if s.empty:
                    continue
                ax.scatter(s["Identity"], s[m], s=8, color=col, alpha=.5, edgecolor="none",
                           label=f"v2 {cm} (n={len(s)})", zorder=2)
                xs, ys = binned(s["Identity"].values, s[m].values, edges)
                ax.plot(xs, ys, color=col, lw=2.2, zorder=5)
                r2, g2 = spearman(s["Identity"], s[m]), gene_centred(s, "Identity", m)
                rows.append(dict(Metric=label(m), Identity=KINDS[kind][2], Series=f"v2 {cm}", N=len(s),
                                 Spearman_pooled=r2, Spearman_gene_centred=g2))
                txt.append(f"v2 {cm}: ρ={r2:+.2f} (within-gene {g2:+.2f})")
            if have_v1:
                s1 = d.dropna(subset=[m + "__v1"]).rename(columns={m + "__v1": "_y1"})
                r1, g1 = spearman(s1["Identity"], s1["_y1"]), gene_centred(s1, "Identity", "_y1")
                rows.append(dict(Metric=label(m), Identity=KINDS[kind][2], Series="v1 closest", N=len(s1),
                                 Spearman_pooled=r1, Spearman_gene_centred=g1))
                txt.append(f"v1 closest: ρ={r1:+.2f} (within-gene {g1:+.2f})")
            ax.text(.02, .98, "\n".join(txt), transform=ax.transAxes, va="top", fontsize=8,
                    bbox=dict(fc="white", ec="#cccccc", alpha=.85))
            ax.set_xlabel(f"{KINDS[kind][2]} identity between the v2 variant and its closest v1 variant (%)")
            ax.set_title(f"{KINDS[kind][2]} identity", fontsize=10)
        axs[0].set_ylabel(label(m))
        axs[0].legend(fontsize=7.5, frameon=False, loc="lower right")
        fig.suptitle(f"{label(m)}  vs  identity to v1     (each pair appears twice at the same x: grey = its v1 variant, "
                     f"colour = the v2 variant; lines = bin medians)", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out_dir, "tradeoff", f"{safe(label(m))}.png"), dpi=140)
        plt.close(fig)

        # overview table (median / min / max), nt pairing
        for name, s in [("v1 closest", f[m + "__v1"] if (m + "__v1") in f else None)] + \
                       [(f"v2 {cm}", f.loc[f.codon_method == cm, m]) for cm in V2_COLS]:
            if s is None:
                continue
            s = s.dropna()
            if len(s):
                overview.append(dict(Metric=label(m), Group=name, N=len(s), Median=s.median(), Min=s.min(), Max=s.max()))

    pd.DataFrame(rows).round(3).to_csv(os.path.join(a.out_dir, "tradeoff_summary.csv"), index=False)
    pd.DataFrame(overview).round(3).to_csv(os.path.join(a.out_dir, "metric_overview.csv"), index=False)
    with open(os.path.join(a.out_dir, "skipped_metrics.txt"), "w") as fh:
        fh.write("\n".join(skipped) + "\n")
    if skipped:
        print("\nskipped (no variation):\n  " + "\n  ".join(skipped))
    print(f"\nplotted {len(mets) - len(skipped)} metrics -> '{a.out_dir}/tradeoff/'")


if __name__ == "__main__":
    main()
