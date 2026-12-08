#!/usr/bin/env python3
# Usage:
#   python evaluate.py [--pred-dir DIR] [--ref-dir DIR] [--out-dir DIR] [--workers W] [--save-pdb]
# Example:
#   uv run scripts/evaluate.py --pred-dir predictions/test --ref-dir data/chains/test --out-dir results/test
#
# Compares every <pred-dir>/<id>.pdb with the ground truth <ref-dir>/<id>.cif.
# Writes <out-dir>/metrics.csv (proteinID,RMSD,TM_score,GDT_TS,lDDT) and plots:
#   distributions.png  histogram of each metric
#   vs_length.png      each metric against reference length (residues with CA)
#   correlations.png   TM-score against the other metrics
# With --save-pdb also writes <out-dir>/pdb/<id>_ref_ca.pdb (CA reference) and
# <id>_pred_lddt.pdb (prediction with per-residue lDDT as B-factor, -1 = not scored).
# Proteins that fail are reported and left out of the CSV.
import argparse
import csv
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import metrics

COLUMNS = ["proteinID", "RMSD", "TM_score", "GDT_TS", "lDDT"]
LABELS = {"RMSD": "RMSD [Å]", "TM_score": "TM-score", "GDT_TS": "GDT_TS", "lDDT": "lDDT (CA)"}


def evaluate_one(pred_pdb, ref_cif, tmp_dir, pdb_dir=None):
    ref_pdb = Path(pdb_dir or tmp_dir) / f"{pred_pdb.stem}_ref_ca.pdb"
    lddt_pdb = Path(pdb_dir) / f"{pred_pdb.stem}_pred_lddt.pdb" if pdb_dir else None
    length = metrics.write_reference_ca(ref_cif, ref_pdb)
    scores = metrics.tm_score(pred_pdb, ref_pdb)
    scores["lDDT"] = metrics.lddt(pred_pdb, ref_pdb, lddt_pdb)
    return {"proteinID": pred_pdb.stem, **scores}, length


# Plotting
def plot_distributions(path, rows):
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    for ax, name in zip(axes.flat, LABELS):
        ax.hist([row[name] for row in rows], bins=30, color="tab:blue", alpha=0.8)
        ax.set(xlabel=LABELS[name], ylabel="proteins")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_vs_length(path, rows, lengths):
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    for ax, name in zip(axes.flat, LABELS):
        ax.scatter(lengths, [row[name] for row in rows], s=8, alpha=0.6)
        ax.set(xlabel="reference length [residues]", ylabel=LABELS[name], xscale="log")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_correlations(path, rows):
    tm = [row["TM_score"] for row in rows]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    for ax, name in zip(axes, ["RMSD", "GDT_TS", "lDDT"]):
        ax.scatter(tm, [row[name] for row in rows], s=8, alpha=0.6)
        ax.set(xlabel=LABELS["TM_score"], ylabel=LABELS[name])
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Evaluate predicted structures against the ground truth")
    parser.add_argument("--pred-dir", type=Path, default=Path("predictions/test"))
    parser.add_argument("--ref-dir", type=Path, default=Path("data/chains/test"))
    parser.add_argument("--out-dir", type=Path, default=Path("results/test"))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--save-pdb", action="store_true", help="keep CA references and lDDT-colored predictions")
    args = parser.parse_args()

    pdb_dir = args.out_dir / "pdb" if args.save_pdb else None
    if pdb_dir:
        pdb_dir.mkdir(parents=True, exist_ok=True)

    pairs = []
    for pred_pdb in sorted(args.pred_dir.glob("*.pdb")):
        ref_cif = args.ref_dir / f"{pred_pdb.stem}.cif"
        if ref_cif.exists():
            pairs.append((pred_pdb, ref_cif))
        else:
            print(f"{pred_pdb.stem}: no reference {ref_cif}, skipped")
    if not pairs:
        raise SystemExit(f"no predictions with a reference in {args.pred_dir}")

    def run(pair):
        try:
            return evaluate_one(*pair, tmp_dir, pdb_dir)
        except Exception as e:  # one broken structure should not stop the run
            print(f"{pair[0].stem}: failed: {e}")
            return None

    with tempfile.TemporaryDirectory() as tmp_dir, ThreadPoolExecutor(args.workers) as pool:
        results = [r for r in pool.map(run, pairs) if r is not None]
    rows = [row for row, _ in results]
    lengths = [length for _, length in results]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.out_dir / "metrics.csv"
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    plot_distributions(args.out_dir / "distributions.png", rows)
    plot_vs_length(args.out_dir / "vs_length.png", rows, lengths)
    plot_correlations(args.out_dir / "correlations.png", rows)

    print(f"{len(rows)}/{len(pairs)} proteins evaluated -> {csv_path}")
    for name in LABELS:
        values = np.array([row[name] for row in rows])
        print(f"  {name:<8} mean {values.mean():7.3f}  median {np.median(values):7.3f}  "
              f"min {values.min():7.3f}  max {values.max():7.3f}  "
              f"r(TM) {np.corrcoef(values, [row['TM_score'] for row in rows])[0, 1]:5.2f}")


if __name__ == "__main__":
    main()
