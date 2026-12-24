import numpy as np
import pandas as pd
from pymcdm.methods import TOPSIS
from pymcdm.normalizations import minmax_normalization
from pymcdm.weights import critic_weights

INPUT_FILE = "merged_Top1_selection.xlsx"
SHEET_NAME = "Sheet1"

# Exact 15 metrics & directions:
#  1 = higher raw value is better (profit)
# -1 = lower raw value is better (cost)
METRIC_TYPES = {
    "CAI": 1,
    "tAI": 1,
    "minmax_mean": 1,
    "GC_pct": -1,
    "GC_max_60bp": -1,
    "GC3_pct": 1,
    "CpG_density_per100bp": -1,
    "TIS_accessibility_5p": 1,
    "win_unpaired_5p_pct": 1,
    "MFE_min_window": 1,
    "stable_structure_count": -1,
    "repeat_count_10bp": -1,
    "tm_5p_30nt": -1,
    "win_worst_40nt_dG": 1,
    "win_hairpins_below_cutoff": -1,
}


def compute_critic_weights(full_matrix: np.ndarray, types: np.ndarray) -> np.ndarray:
    w = critic_weights(full_matrix, types)
    assert np.all(np.isfinite(w)) and np.all(w >= 0), "Invalid weights in CRITIC"
    assert np.isclose(w.sum(), 1.0, atol=1e-6), f"Weights do not sum to 1.0: {w.sum()}"
    return w


def run_combination(df: pd.DataFrame, metrics: list, types: np.ndarray):
    full_matrix = df[metrics].to_numpy(dtype=float)
    weights = compute_critic_weights(full_matrix, types)
    metric_mins = full_matrix.min(axis=0)
    metric_maxs = full_matrix.max(axis=0)

    evaluator = TOPSIS(normalization_function=minmax_normalization)

    scores = np.zeros(len(df), dtype=float)
    ranks = np.zeros(len(df), dtype=int)

    for _, grp in df.groupby("Name", sort=False):
        sub_matrix = grp[metrics].to_numpy(dtype=float)

        # Guard against flat columns where all cohorts in a gene have identical values
        varying = np.ptp(sub_matrix, axis=0) > 0
        if not np.any(varying):
            sc = np.full(len(grp), 1.0, dtype=float)
        else:
            w_sub = weights[varying] / weights[varying].sum()
            sc = evaluator(sub_matrix[:, varying], w_sub, types[varying])
            sc = np.nan_to_num(sc, nan=1.0)

        rk = (
            pd.Series(sc, index=grp.index)
            .rank(ascending=False, method="min")
            .astype(int)
        )
        scores[grp.index] = sc
        ranks[grp.index] = rk.to_numpy()

    weights_df = pd.DataFrame(
        {
            "Metric": metrics,
            "Weight": np.round(weights, 6),
            "Min": np.round(metric_mins, 6),
            "Max": np.round(metric_maxs, 6),
        }
    )

    # Keep all input columns except Rank_* columns, then append Score & Rank at the end
    keep_cols = [c for c in df.columns if not c.startswith("Rank_")]
    results_df = df[keep_cols].copy()
    results_df["CRITIC_TOPSIS_Score"] = np.round(scores, 6)
    results_df["CRITIC_TOPSIS_Rank"] = ranks

    out_file = "Top1_selection_CRITIC_TOPSIS.xlsx"
    weight_sheet = "critic_weights_min_max"
    result_sheet = "CRITIC_TOPSIS_Results"

    with pd.ExcelWriter(out_file, engine="openpyxl") as writer:
        weights_df.to_excel(writer, sheet_name=weight_sheet, index=False)
        results_df.to_excel(writer, sheet_name=result_sheet, index=False)

    print(f"Saved '{out_file}' -> sheets: ['{weight_sheet}', '{result_sheet}']")


def main():
    df = pd.read_excel(INPUT_FILE, sheet_name=SHEET_NAME)
    metrics = list(METRIC_TYPES.keys())
    types = np.array([METRIC_TYPES[m] for m in metrics], dtype=int)

    missing = [c for c in ["Name", "Cohort"] + metrics if c not in df.columns]
    assert not missing, f"Missing required columns: {missing}"
    assert not df[metrics].isna().any().any(), "Input contains NaN values in metric columns!"

    run_combination(df, metrics, types)


if __name__ == "__main__":
    main()
