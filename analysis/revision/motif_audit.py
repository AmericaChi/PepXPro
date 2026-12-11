"""Shared identical peptide segments (core motifs) in Benchmark v1 (Reviewer 2, Major 6).

For every pair of v1 peptides (2,415 pairs), all identical contiguous segments of >= 4 residues
shared by the two sequences are found (exact local matches). For each shared segment the script
reports:
  - whether it lies at the interface in BOTH complexes: a majority of its residues have a heavy
    atom within 4.5 A of the receptor (exported structures; same definition as n_contacts);
  - the receptor TM-score of the pair (pipeline matrix, as in v1_pairwise.py).

Usage:  conda activate pepxpro && python motif_audit.py
Outputs: motif_audit.txt (summary), motif_audit.tsv (one row per pair with a shared segment)
"""
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRAPE = ROOT / "scrape"
K = 4
CUT = 4.5
THREE2ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
             "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
             "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def as_list(d, k):
    v = d.get(k, [])
    return v if isinstance(v, list) else [v]


def interface_profile(pid, pep, recs):
    """Return (sequence, per-residue interface flags) of the peptide in the exported structure."""
    d = MMCIF2Dict(str(SCRAPE / "fixed_cif" / f"{pid}.cif"))
    g = lambda k: as_list(d, f"_atom_site.{k}")
    ch, el, comp, seq_id = g("auth_asym_id"), g("type_symbol"), g("label_comp_id"), g("label_seq_id")
    xyz = np.array([g("Cartn_x"), g("Cartn_y"), g("Cartn_z")], float).T
    heavy = np.array([e.upper() not in ("H", "D") for e in el])
    is_pep = np.array([c == pep for c in ch]) & heavy
    is_rec = np.array([c in recs for c in ch]) & heavy
    near = np.isfinite(cKDTree(xyz[is_rec]).query(xyz[is_pep], distance_upper_bound=CUT)[0])
    order, flag, names = [], {}, {}
    for i, n in zip(np.where(is_pep)[0], near):
        r = seq_id[i]
        if r not in flag:
            order.append(r); flag[r] = False; names[r] = comp[i]
        flag[r] |= bool(n)
    seq = "".join(THREE2ONE.get(names[r], "X") for r in order)
    return seq, [flag[r] for r in order]


def shared_segments(a, b, k=K):
    """All maximal identical segments of length >= k: list of (segment, start_a, start_b)."""
    n, m = len(a), len(b)
    L = np.zeros((n + 1, m + 1), int)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if a[i - 1] == b[j - 1]:
                L[i, j] = L[i - 1, j - 1] + 1
    out = []
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            l = L[i, j]
            if l >= k and (i == n or j == m or a[i] != b[j]):  # maximal: cannot be extended
                out.append((a[i - l:i], i - l, j - l))
    return out


def main():
    merged = {r["pdb_id"]: r for r in csv.DictReader(open(SCRAPE / "outputs" / "summary_merged.tsv"), delimiter="\t")}
    ids = [r["pdb_id"] for r in csv.DictReader(open(ROOT / "pepxpro_benchmark" / "v1" / "sample.tsv"), delimiter="\t")]
    tm = {}
    for r in csv.DictReader(open(HERE / "v1_pairwise_all.tsv"), delimiter="\t"):
        tm[frozenset((r["a"], r["b"]))] = float(r["tm"])
    prof = {}
    for pid in ids:
        e = merged[pid]
        prof[pid] = interface_profile(pid, e["peptide"].split(":")[0], set(e["receptor"].split(":")[0]))
    rows = []
    for a, b in combinations(ids, 2):
        (sa, fa), (sb, fb) = prof[a], prof[b]
        for seg, ia, ib in shared_segments(sa, sb):
            na, nb = sum(fa[ia:ia + len(seg)]), sum(fb[ib:ib + len(seg)])
            iface = na * 2 >= len(seg) and nb * 2 >= len(seg)
            rows.append(dict(pdb_a=a, pdb_b=b, segment=seg, length=len(seg), pep_a=sa, pep_b=sb,
                             interface_residues_a=na, interface_residues_b=nb,
                             at_interface_both="yes" if iface else "no",
                             receptor_tm=round(tm.get(frozenset((a, b)), float("nan")), 3)))
    pairs = {(r["pdb_a"], r["pdb_b"]) for r in rows}
    pairs_if = {(r["pdb_a"], r["pdb_b"]) for r in rows if r["at_interface_both"] == "yes"}
    pairs_if_tm = {(r["pdb_a"], r["pdb_b"]) for r in rows if r["at_interface_both"] == "yes" and r["receptor_tm"] >= 0.5}
    lines = [
        f"Benchmark v1: {len(ids)} peptides, {len(ids) * (len(ids) - 1) // 2} pairs; shared identical segment >= {K} residues",
        f"Pairs sharing a segment of >= {K} identical residues: {len(pairs)}",
        f"  of which the segment is at the interface in both complexes (majority of residues within {CUT} A of receptor): {len(pairs_if)}",
        f"  of which, in addition, the receptors are structurally similar (TM-score >= 0.5): {len(pairs_if_tm)}",
        f"Longest shared segment: {max((r['length'] for r in rows), default=0)} residues",
        "", "Pairs:",
    ] + [f"  {r['pdb_a']}-{r['pdb_b']}: {r['segment']} ({r['length']} aa) | {r['pep_a']} / {r['pep_b']} | "
         f"interface residues {r['interface_residues_a']}/{r['interface_residues_b']} -> both: {r['at_interface_both']} | "
         f"receptor TM {r['receptor_tm']}" for r in sorted(rows, key=lambda r: -r["length"])]
    (HERE / "motif_audit.txt").write_text("\n".join(lines) + "\n")
    if rows:
        with open(HERE / "motif_audit.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
            w.writeheader(); w.writerows(rows)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
