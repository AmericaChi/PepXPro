"""Maximum pairwise peptide identity and receptor TM-score within Benchmark v1 (Reviewer 2, Major 6).

Peptide identity uses the same definition as genSample filter_peptide_redundancy() (global
Needleman-Wunsch, BLOSUM62, identities / alignment length); TM-scores come from the pipeline
matrix (scrape/outputs/tm_score_matrix.npz, symmetrised with the maximum of both normalisations).
Writes v1_pairwise.txt (summary and distributions), v1_pairwise_top.tsv and v1_pairwise_all.tsv.
"""
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
merged = {r["pdb_id"]: r for r in csv.DictReader(open(ROOT / "scrape/outputs/summary_merged.tsv"), delimiter="\t")}
ids = [r["pdb_id"] for r in csv.DictReader(open(ROOT / "pepxpro_benchmark/v1/sample.tsv"), delimiter="\t")]

aln = PairwiseAligner()
aln.substitution_matrix = substitution_matrices.load("BLOSUM62")
aln.open_gap_score, aln.extend_gap_score, aln.mode = -10, -0.5, "global"


def identity(a, b):
    al = next(iter(aln.align(a, b)))
    n = al.shape[1]
    return sum(a[i] == b[j] for i, j in zip(*al.indices) if i >= 0 and j >= 0) / n if n else 0.0


TM = np.load(ROOT / "scrape/outputs/tm_score_matrix.npz")["matrix"].astype(float)
TM = np.maximum(TM, TM.T)
TM_IDX = {p.strip(): k for k, p in enumerate(open(ROOT / "scrape/outputs/tm_score_ids.txt")) if p.strip()}

rows = []
for a, b in combinations(ids, 2):
    sa, sb = merged[a]["peptide_seq"], merged[b]["peptide_seq"]
    tm = TM[TM_IDX[a], TM_IDX[b]] if a in TM_IDX and b in TM_IDX else np.nan
    rows.append(dict(a=a, b=b, pep_id=identity(sa, sb), tm=tm, seq_a=sa, seq_b=sb))

pid = np.array([r["pep_id"] for r in rows])
tm = np.array([r["tm"] for r in rows])
out = [f"Benchmark v1: {len(ids)} entries, {len(rows)} unique pairs",
       f"Peptide identity: max {pid.max():.3f}, median {np.median(pid):.3f}, pairs >0.5: {(pid > 0.5).sum()}",
       f"Receptor TM-score: max {np.nanmax(tm):.3f}, median {np.nanmedian(tm):.3f}, "
       f"pairs >0.5: {(tm > 0.5).sum()}, pairs covered: {np.isfinite(tm).sum()}"]


def dist(name, x, edges):
    x = x[np.isfinite(x)]
    q = np.percentile(x, [5, 25, 50, 75, 95])
    lines = [f"{name}: mean {x.mean():.3f}, min {x.min():.3f}, "
             f"P5/P25/median/P75/P95 = " + "/".join(f"{v:.3f}" for v in q) + f", max {x.max():.3f}"]
    counts, _ = np.histogram(x, bins=edges)
    for lo, hi, c in zip(edges[:-1], edges[1:], counts):
        lines.append(f"  [{lo:.1f}, {hi:.1f}{')' if hi < edges[-1] else ']'}: {c:5d} ({100 * c / len(x):5.1f}%)")
    return lines


out += ["", "Distributions (all pairs)"]
out += dist("Peptide identity", pid, np.round(np.arange(0, 1.01, 0.1), 1))
out += dist("Receptor TM-score", tm, np.round(np.arange(0, 1.01, 0.1), 1))
print("\n".join(out))
(HERE / "v1_pairwise.txt").write_text("\n".join(out) + "\n")
with open(HERE / "v1_pairwise_top.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: -r["pep_id"])[:20])
with open(HERE / "v1_pairwise_all.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
