import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

INPUT_FILE = "cho_rank.xlsx"
SHEET_NAME = "CRITIC_TOPSIS_Results"
OUT_DIR = "rank1_pct_change_plots"
os.makedirs(OUT_DIR, exist_ok=True)

METRICS = [
    "CAI", "tAI", "minmax_mean",
    "GC_pct", "GC_max_60bp", "GC3_pct", "CpG_density_per100bp",
    "TIS_accessibility_5p", "win_unpaired_5p_pct", "MFE_min_window",
    "stable_structure_count", "repeat_count_10bp", "tm_5p_30nt",
    "win_worst_40nt_dG", "win_hairpins_below_cutoff"
]

df = pd.read_excel(INPUT_FILE, sheet_name=SHEET_NAME)

# 1. Extract GeneArt baseline and Rank 1 DNAChisel per gene
rows = []
for gene, gdf in df.groupby("Name", sort=False):
    ga = gdf[gdf["Source"] == "GeneArt"]
    dc = gdf[gdf["Source"] == "DNAChisel"]
    if ga.empty or dc.empty:
        continue

    ga_row = ga.iloc[0]
    best_dc = dc.sort_values(
        by=["CRITIC_TOPSIS_Rank", "CRITIC_TOPSIS_Score"],
        ascending=[True, False]
    ).iloc[0]

    rec = {"Name": gene}
    for m in METRICS:
        ga_v, dc_v = ga_row[m], best_dc[m]
        if pd.isna(ga_v) or pd.isna(dc_v):
            rec[m] = np.nan
        elif ga_v == 0:
            rec[m] = 0.0 if dc_v == 0 else np.nan
        else:
            rec[m] = ((dc_v - ga_v) / abs(ga_v)) * 100.0
    rows.append(rec)

pct_df = pd.DataFrame(rows)

# 2. Generate one clean PNG per metric
rng = np.random.default_rng(42)

# Colors matching your 2nd reference plot
POINT_COLOR = "#1F77B4"      # Dark blue for all Rank 1 DNAChisel genes
GENEART_COLOR = "#D95F02"    # Orange for GeneArt baseline (0%)
GRID_COLOR = "#E6E6E6"
SPINE_COLOR = "#B0B0B0"

for metric in METRICS:
    vals = pct_df[metric].dropna().values
    med = np.median(vals)
    y_jitter = rng.uniform(-0.28, 0.28, size=len(vals))

    fig, ax = plt.subplots(figsize=(10.5, 4.2))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    # Subtle vertical gridlines (like your 2nd plot)
    ax.grid(axis="x", color=GRID_COLOR, linestyle="-", linewidth=0.9, zorder=0)

    # Subtle horizontal center line
    ax.axhline(0, color="#D8D8D8", linewidth=1.2, zorder=1)

    # All Rank 1 DNAChisel genes in dark blue
    ax.scatter(
        vals, y_jitter,
        color=POINT_COLOR,
        s=28,
        alpha=0.55,
        edgecolors="white",
        linewidths=0.35,
        zorder=3,
        label=f"Rank 1 DNAChisel (n = {len(vals)})"
    )

    # GeneArt baseline at 0% in orange
    ax.axvline(
        0, color=GENEART_COLOR, linestyle="-", linewidth=2.2, zorder=4,
        label="GeneArt baseline (0%)"
    )

    # Clean dashed median line
    ax.axvline(
        med, color="#333333", linestyle="--", linewidth=1.5, zorder=4,
        label=f"Median ({med:+.1f}%)"
    )

    # Clean axes & generous padding
    ax.set_yticks([])
    ax.set_ylim(-0.48, 0.48)
    ax.set_xlabel("% change with respect to GeneArt", fontsize=11, labelpad=8, color="#222222")
    ax.tick_params(axis="x", labelsize=10, colors="#222222", length=0, pad=6)

    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color(SPINE_COLOR)
    ax.spines["bottom"].set_linewidth(1.0)

    # Title & subtitle (left-aligned, matching your 2nd plot)
    fig.text(
        0.06, 0.90,
        f"Percent Change from GeneArt — {metric}",
        fontsize=14, fontweight="bold", color="#111111"
    )

    ax.legend(
        loc="upper right",
        bbox_to_anchor=(1.0, 1.18),
        frameon=False,
        ncol=3,
        fontsize=9.2,
        handletextpad=0.5,
        columnspacing=1.2
    )

    plt.subplots_adjust(left=0.06, right=0.96, top=0.74, bottom=0.20)
    out_path = os.path.join(OUT_DIR, f"pct_change_{metric}.png")
    fig.savefig(out_path, dpi=220, facecolor="white")
    plt.close(fig)

print(f"Done! Saved {len(METRICS)} separate PNGs inside '{OUT_DIR}/'")
