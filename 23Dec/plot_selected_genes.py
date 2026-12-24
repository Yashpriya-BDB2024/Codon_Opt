import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

INPUT_FILE = "cho_rank.xlsx"
SHEET_NAME = "CRITIC_TOPSIS_Results"
OUT_DIR = "cho_plots"
os.makedirs(OUT_DIR, exist_ok=True)

SELECTED_GENES = [
    "Bsyn-3091", "wt_mIgG2a", "KTX26m", "ANV33-HC", "ANV33-LC",
    "Mira_5_VH_pTT5", "G5_269F1C11_HC_IgG2b", "IgG4_S228P_5aa_HD",
    "220_HC1_New_SP", "B219_CD3_scFv_Knob", "L3 masked il-12m-2",
    "MP40-CBD", "Spike_trimer_T4a-His", "Cyno_TCRB17"
]

PLOT_GROUPS = {
    "1_translation": (
        "Translation Efficiency",
        ["CAI", "tAI", "minmax_mean"]
    ),
    "2_composition": (
        "GC & CpG Composition",
        ["GC_pct", "GC_max_60bp", "GC3_pct", "CpG_density_per100bp"]
    ),
    "3_structure": (
        "5' Accessibility, Structure & Repeats",
        [
            "TIS_accessibility_5p", "win_unpaired_5p_pct", "MFE_min_window",
            "stable_structure_count", "repeat_count_10bp", "tm_5p_30nt",
            "win_worst_40nt_dG", "win_hairpins_below_cutoff"
        ]
    ),
}

def assign_label_heights(items, x_span, min_gap_frac=0.055, base_y=0.30, step_y=0.30):
    """
    Prevents horizontal & vertical label overlap.
    items: list of dicts with keys 'x', 'label', 'color', 'is_geneart'
    Returns list of dicts with added 'y' coordinate.
    """
    min_gap = x_span * min_gap_frac
    # Track placed labels per level: levels[level_idx] = list of x positions
    levels = []
    placed = []

    # Place GeneArt slightly prioritized so it stays clean
    for it in sorted(items, key=lambda d: (d["x"], 0 if not d["is_geneart"] else 1)):
        x = it["x"]
        chosen_level = 0
        while True:
            if chosen_level >= len(levels):
                levels.append([])
            if all(abs(x - px) >= min_gap for px in levels[chosen_level]):
                levels[chosen_level].append(x)
                break
            chosen_level += 1
        it_out = dict(it)
        it_out["y"] = base_y + chosen_level * step_y
        it_out["level"] = chosen_level
        placed.append(it_out)
    return placed, len(levels)

df = pd.read_excel(INPUT_FILE, sheet_name=SHEET_NAME)
df = df[df["Name"].isin(SELECTED_GENES)].copy()

for gene in SELECTED_GENES:
    gdf = df[df["Name"] == gene].copy()
    if gdf.empty:
        print(f"Skipping {gene} (not found)")
        continue

    safe_gene = gene.replace(" ", "_").replace("/", "_")

    for tag, (group_title, metrics) in PLOT_GROUPS.items():
        n = len(metrics)
        fig, axes = plt.subplots(n, 1, figsize=(8.8, 1.55 * n + 1.05))
        if n == 1:
            axes = [axes]

        for ax, metric in zip(axes, metrics):
            vals = gdf[metric].dropna()
            if vals.empty:
                ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
                continue

            vmin, vmax = vals.min(), vals.max()
            span = vmax - vmin
            pad = span * 0.14 if span > 0 else max(abs(vmin) * 0.1, 0.5)
            x_lo, x_hi = vmin - pad, vmax + pad
            x_span = x_hi - x_lo
            ax.set_xlim(x_lo, x_hi)

            # Baseline styling
            ax.axhline(0, color="#CCCCCC", linewidth=1.2, zorder=1)
            ax.grid(axis="x", linestyle="-", color="#EEEEEE", linewidth=0.8, zorder=0)
            ax.set_yticks([])
            for spine in ["top", "right", "left"]:
                ax.spines[spine].set_visible(False)
            ax.spines["bottom"].set_color("#AAAAAA")
            ax.set_ylabel(
                metric, rotation=0, ha="right", va="center",
                labelpad=12, fontsize=9.5, color="#333333"
            )

            # Group exact same (x, source) so identical variants share one marker
            grouped = {}
            for _, row in gdf.iterrows():
                val = row[metric]
                if pd.isna(val):
                    continue
                src = str(row["Source"]).strip()
                rk = int(row["CRITIC_TOPSIS_Rank"])
                key = (round(float(val), 6), src)
                grouped.setdefault(key, []).append(rk)

            # Plot markers first
            label_items = []
            for (x_val, src), ranks in sorted(grouped.items()):
                ranks_str = ",".join(str(r) for r in sorted(set(ranks)))
                is_ga = (src == "GeneArt")
                if is_ga:
                    ax.scatter(
                        x_val, 0, marker="*", s=240, color="#F28E2B",
                        edgecolor="#B35900", linewidth=0.8, zorder=5
                    )
                    label_items.append({
                        "x": x_val, "label": ranks_str,
                        "color": "#B35900", "is_geneart": True
                    })
                else:
                    ax.scatter(
                        x_val, 0, marker="o", s=95, color="#1F77B4",
                        edgecolor="white", linewidth=0.8, zorder=4
                    )
                    label_items.append({
                        "x": x_val, "label": ranks_str,
                        "color": "#1F77B4", "is_geneart": False
                    })

            # Resolve label collisions and place labels
            placed, n_levels = assign_label_heights(
                label_items, x_span=x_span, min_gap_frac=0.055, base_y=0.30, step_y=0.30
            )
            top_y = max(0.95, 0.30 + n_levels * 0.30 + 0.18)
            ax.set_ylim(-0.45, top_y)

            for it in placed:
                if it["level"] > 0:
                    ax.plot(
                        [it["x"], it["x"]], [0.12, it["y"] - 0.04],
                        color="#BBBBBB", linewidth=0.7, linestyle=":", zorder=2
                    )
                ax.text(
                    it["x"], it["y"], it["label"], ha="center", va="bottom",
                    fontsize=8.5, fontweight="bold", color=it["color"], zorder=6
                )

        fig.suptitle(
            f"{gene} — {group_title} (DNAChisel vs. GeneArt)",
            fontsize=12.5, fontweight="bold", y=0.985, x=0.06, ha="left"
        )
        fig.text(
            0.06, 0.945 if n > 4 else 0.915,
            "Label = CRITIC-TOPSIS rank (1 = best)   |   ● DNAChisel   ★ GeneArt   |   x-axis scaled per gene",
            fontsize=9.2, color="#444444"
        )

        plt.tight_layout(rect=[0.02, 0.0, 1.0, 0.93 if n > 4 else 0.89])
        out_path = os.path.join(OUT_DIR, f"{safe_gene}_{tag}.png")
        fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")
        plt.close(fig)

print(f"Done! Saved plots to '{OUT_DIR}/'")
