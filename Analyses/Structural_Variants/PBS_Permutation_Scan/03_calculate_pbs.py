#!/usr/bin/env python3
"""
Compute per-variant Population Branch Statistic (PBS) across observed ('True') and 999 permuted FST tables.
Original implementation by Riccardo Rossi; updated to index multi-SV records at identical (CHROM, POS) coordinates
by line index so co-located SVs are never summed together, and to guard against FST == 1.0 domain errors.
"""
import math
import os
import sys

def compute_pbs_for_iteration(fst_dir, out_dir, iteration_label, populations=("isr", "ita", "spa")):
    os.makedirs(out_dir, exist_ok=True)
    pairs = [
        (populations[0], populations[1]),
        (populations[0], populations[2]),
        (populations[1], populations[2]),
    ]
    pair_records = {}
    for p1, p2 in pairs:
        fname = os.path.join(fst_dir, f"{iteration_label}_{p1}_{p2}.weir.fst")
        if not os.path.exists(fname):
            fname = os.path.join(fst_dir, f"{iteration_label}_{p2}_{p1}.weir.fst")
        rows = []
        with open(fname, "r", encoding="utf-8") as fh:
            next(fh, None)  # skip header
            for row_idx, line in enumerate(fh):
                chrom, pos, fst_str = line.rstrip("\n").split("\t")[:3]
                if fst_str in ("-nan", "nan", "NA"):
                    t_val = float("nan")
                else:
                    fst_val = max(0.0, min(float(fst_str), 0.999999))
                    t_val = -math.log10(1.0 - fst_val)
                rows.append((chrom, pos, row_idx, t_val))
        pair_records[frozenset((p1, p2))] = rows

    n_variants = len(next(iter(pair_records.values())))
    for focal in populations:
        others = [p for p in populations if p != focal]
        out_path = os.path.join(out_dir, f"{iteration_label}_{focal}.pbs.tsv")
        with open(out_path, "w", encoding="utf-8") as out_fh:
            out_fh.write("CHROM\tPOS\tROW_IDX\tPBS\n")
            for idx in range(n_variants):
                chrom, pos, _, t_ab = pair_records[frozenset((focal, others[0]))][idx]
                _, _, _, t_ac       = pair_records[frozenset((focal, others[1]))][idx]
                _, _, _, t_bc       = pair_records[frozenset((others[0], others[1]))][idx]
                pbs = (t_ab + t_ac - t_bc) / 2.0
                out_fh.write(f"{chrom}\t{pos}\t{idx}\t{pbs:.8f}\n")

if __name__ == "__main__":
    fst_folder = sys.argv[1] if len(sys.argv) > 1 else "fst_files"
    pbs_folder = sys.argv[2] if len(sys.argv) > 2 else "pbs_files"
    n_perms    = int(sys.argv[3]) if len(sys.argv) > 3 else 999
    compute_pbs_for_iteration(fst_folder, pbs_folder, "True")
    for i in range(1, n_perms + 1):
        compute_pbs_for_iteration(fst_folder, pbs_folder, str(i))
