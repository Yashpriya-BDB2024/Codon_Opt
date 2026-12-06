import argparse
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner

OLD_FILE = "outputs/cho_grid.xlsx"
NEW_FILE = "outputs/cho_grid_v2.xlsx"
OUT_DIR = "outputs/cho_v1_vs_v2_alignment"


def make_global_aligner() -> PairwiseAligner:
    """
    Commercial-safe Biopython Needleman-Wunsch global aligner configured for
    equal-length, frame-locked CDS comparison (match=1, mismatch=0, no gaps).
    """
    aligner = PairwiseAligner(mode="global")
    aligner.match_score = 1.0
    aligner.mismatch_score = 0.0
    aligner.open_gap_score = -1e6
    aligner.extend_gap_score = -1e6
    return aligner


def safe_filename(name: str, used: set[str]) -> str:
    """Sanitize gene 'Name' into a valid, unique Excel filename."""
    cleaned = re.sub(r'[\\/*?:"<>|]', "_", str(name)).strip() or "Gene"
    base = cleaned
    idx = 1
    while cleaned.lower() in used:
        cleaned = f"{base}_{idx}"
        idx += 1
    used.add(cleaned.lower())
    return cleaned


def to_codons(seq: str) -> tuple[str, ...]:
    """Split clean CDS string into in-frame 3-nt codon tuples."""
    s = "".join(seq.split()).upper().replace("U", "T")
    trim = (len(s) // 3) * 3
    return tuple(s[i : i + 3] for i in range(0, trim, 3))


def process_one_gene(task: tuple) -> tuple[str, float]:
    """Align all v1 x v2 variants for a single gene and write its Excel file atomically."""
    gene, fname, out_dir, old_variants, new_variants, old_ok_series, new_ok_series = task
    t_gene = time.time()
    aligner = make_global_aligner()

    n_old, n_new = len(old_variants), len(new_variants)
    nt_count_mat = np.full((n_old, n_new), np.nan, dtype=np.float64)
    nt_pct_mat = np.full((n_old, n_new), np.nan, dtype=np.float32)
    codon_count_mat = np.full((n_old, n_new), np.nan, dtype=np.float64)
    codon_pct_mat = np.full((n_old, n_new), np.nan, dtype=np.float32)

    old_idx = np.where(pd.notna(old_ok_series))[0]
    new_idx = np.where(pd.notna(new_ok_series))[0]

    if len(old_idx) > 0 and len(new_idx) > 0:
        old_seqs = ["".join(s.split()).upper().replace("U", "T") for s in old_ok_series[old_idx]]
        new_seqs = ["".join(s.split()).upper().replace("U", "T") for s in new_ok_series[new_idx]]

        seq_len = len(old_seqs[0])
        n_codons = seq_len // 3
        assert all(len(s) == seq_len for s in old_seqs) and all(len(s) == seq_len for s in new_seqs), (
            f"Sequence length mismatch found for {gene}"
        )

        old_codons = [to_codons(s) for s in old_seqs]
        new_codons = [to_codons(s) for s in new_seqs]

        nt_cnt_sub = np.empty((len(old_seqs), len(new_seqs)), dtype=np.float64)
        cod_cnt_sub = np.empty((len(old_seqs), len(new_seqs)), dtype=np.float64)

        for i, (s1, c1) in enumerate(zip(old_seqs, old_codons)):
            for j, (s2, c2) in enumerate(zip(new_seqs, new_codons)):
                nt_cnt_sub[i, j] = aligner.score(s1, s2)
                cod_cnt_sub[i, j] = aligner.score(c1, c2)

        nt_count_mat[np.ix_(old_idx, new_idx)] = nt_cnt_sub
        nt_pct_mat[np.ix_(old_idx, new_idx)] = np.round((nt_cnt_sub / seq_len) * 100.0, 2)

        codon_count_mat[np.ix_(old_idx, new_idx)] = cod_cnt_sub
        codon_pct_mat[np.ix_(old_idx, new_idx)] = np.round((cod_cnt_sub / n_codons) * 100.0, 2)

    def to_df(mat: np.ndarray) -> pd.DataFrame:
        df_out = pd.DataFrame(mat, index=old_variants, columns=new_variants)
        df_out.index.name = "Old_Variant (v1)"
        return df_out

    final_path = os.path.join(out_dir, f"{fname}.xlsx")
    tmp_path = os.path.join(out_dir, f".{fname}.{os.getpid()}.tmp.xlsx")

    with pd.ExcelWriter(tmp_path, engine="openpyxl") as writer:
        to_df(nt_count_mat).to_excel(writer, sheet_name="Nt_Identity_Count")
        to_df(nt_pct_mat).to_excel(writer, sheet_name="Nt_Identity_Pct")
        to_df(codon_count_mat).to_excel(writer, sheet_name="Codon_Identity_Count")
        to_df(codon_pct_mat).to_excel(writer, sheet_name="Codon_Identity_Pct")

    os.replace(tmp_path, final_path)
    return gene, time.time() - t_gene


def main() -> None:
    parser = argparse.ArgumentParser(description="CHO v1 vs v2 pairwise alignment with resume & worker control.")
    parser.add_argument("--workers", type=int, default=20, help="Number of parallel worker processes (default: 20)")
    parser.add_argument("--old-file", default=OLD_FILE, help="Path to v1 Excel file")
    parser.add_argument("--new-file", default=NEW_FILE, help="Path to v2 Excel file")
    parser.add_argument("--out-dir", default=OUT_DIR, help="Output directory for per-gene Excel files")
    parser.add_argument("--overwrite", action="store_true", help="Recompute genes even if output .xlsx already exists")
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(args.out_dir, exist_ok=True)

    # Clean up any leftover temp files from interrupted runs
    for f in os.listdir(args.out_dir):
        if f.endswith(".tmp.xlsx"):
            try:
                os.remove(os.path.join(args.out_dir, f))
            except OSError:
                pass

    cols = ["Name", "Variant", "Status", "Optimized DNA Sequence"]
    df_old = pd.read_excel(args.old_file, sheet_name="Results", usecols=cols)
    df_new = pd.read_excel(args.new_file, sheet_name="Results", usecols=cols)

    old_variants = pd.read_excel(args.old_file, sheet_name="Summary")["Variant"].tolist()
    new_variants = pd.read_excel(args.new_file, sheet_name="Summary")["Variant"].tolist()
    names = list(dict.fromkeys(df_old["Name"].tolist()))

    df_old["OK_Seq"] = np.where(
        (df_old["Status"] == "OK") & df_old["Optimized DNA Sequence"].notna(),
        df_old["Optimized DNA Sequence"],
        np.nan,
    )
    df_new["OK_Seq"] = np.where(
        (df_new["Status"] == "OK") & df_new["Optimized DNA Sequence"].notna(),
        df_new["Optimized DNA Sequence"],
        np.nan,
    )

    used_files: set[str] = set()
    tasks = []
    skipped = 0

    for gene in names:
        fname = safe_filename(gene, used_files)
        out_path = os.path.join(args.out_dir, f"{fname}.xlsx")
        if not args.overwrite and os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            skipped += 1
            continue

        sub_old = df_old[df_old["Name"] == gene].set_index("Variant").reindex(old_variants)
        sub_new = df_new[df_new["Name"] == gene].set_index("Variant").reindex(new_variants)
        tasks.append((
            gene,
            fname,
            args.out_dir,
            old_variants,
            new_variants,
            sub_old["OK_Seq"].to_numpy(),
            sub_new["OK_Seq"].to_numpy(),
        ))

    total_genes = len(names)
    print(f"Total genes: {total_genes} | Already done (skipped): {skipped} | Remaining: {len(tasks)} | Workers: {args.workers}", flush=True)

    if not tasks:
        print("All genes are already completed!", flush=True)
        return

    completed_now = 0
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(process_one_gene, task): task[0] for task in tasks}
        for future in as_completed(futures):
            gene_name, dt = future.result()
            completed_now += 1
            overall_done = skipped + completed_now
            print(f"[{overall_done}/{total_genes}] Finished {gene_name} in {dt:.1f}s (elapsed {time.time() - t0:.1f}s)", flush=True)

    print(f"All {total_genes} Excel files ready inside '{args.out_dir}/' in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
