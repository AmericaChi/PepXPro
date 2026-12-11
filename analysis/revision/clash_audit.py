"""Steric clashes involving PDBFixer-reconstructed atoms (Reviewer 1, Major 3).

Reconstructed atoms are heavy atoms of the exported (fixed) CIF that are absent from the RCSB
assembly file used as pipeline input (matched by coordinates; PDBFixer keeps deposited atoms
unchanged). For every reconstructed atom, all heavy-atom neighbours are checked, both other
reconstructed atoms and original (deposited) atoms.

Clash criterion (MolProbity-style, heavy atoms only):
  overlap = (r_i + r_j) - d,  Bondi vdW radii (C 1.70, N 1.55, O 1.52, S 1.80 A)
  N/O-N/O pairs get a 0.6 A hydrogen-bond allowance (no explicit H atoms).
  clash: overlap >= 0.4 A; categories: mild 0.4-<0.5, moderate 0.5-<0.9, severe >= 0.9 A
  (MolProbity: >= 0.4 A counts as a clash; >= 0.9 A as a severe overlap). Also reported: d < 2.2 A.
Excluded pairs: atoms separated by <= 3 covalent bonds (bond graph from the exported CIF,
including disulfides in _struct_conn), and any pair involving an ion.
Interface: the reconstructed atom's residue has a heavy atom within 4.5 A of the binding partner
(peptide residue vs receptor, receptor residue vs peptide).

Usage:  conda activate pepxpro && python clash_audit.py
Outputs: clash_audit.txt (summary), clash_audit_pairs.tsv (every severe clash)
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from openmm.app import PDBxFile
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRAPE = ROOT / "scrape"
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
SEVERE = 0.4   # minimum overlap counted as a clash
HBOND_ALLOW = 0.6
POLAR = {"N", "O"}
HARD = 2.2
IFACE = 4.5
SETS = {"Benchmark v1": ROOT / "pepxpro_benchmark" / "v1" / "sample.tsv",
        "Merged curated": SCRAPE / "outputs" / "summary_merged.tsv"}


def input_coords(pid, asm):
    d = MMCIF2Dict(str(SCRAPE / "pdb_cache" / f"{pid}-{asm}.cif"))
    xyz = np.array([d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"]], float).T
    return xyz


def exclusions(topology, n_atoms, depth=3):
    nbr = defaultdict(set)
    for a, b in topology.bonds():
        nbr[a.index].add(b.index); nbr[b.index].add(a.index)
    excl = {}
    def within(i):
        if i in excl:
            return excl[i]
        seen, frontier = {i}, {i}
        for _ in range(depth):
            frontier = {k for j in frontier for k in nbr[j]} - seen
            seen |= frontier
        excl[i] = seen
        return seen
    return within


def audit(pid, entry, asm):
    pep = entry["peptide"].split(":")[0]
    recs = set(entry["receptor"].split(":")[0])
    pdbx = PDBxFile(str(SCRAPE / "fixed_cif" / f"{pid}.cif"))
    top = pdbx.topology
    pos = np.array(pdbx.getPositions(asNumpy=True).value_in_unit_system(__import__("openmm").unit.md_unit_system)) * 10.0
    atoms = list(top.atoms())
    heavy = [a for a in atoms if a.element is not None and a.element.symbol in RADII]
    hidx = np.array([a.index for a in heavy])
    hxyz = pos[hidx]
    built = cKDTree(input_coords(pid, asm)).query(hxyz, distance_upper_bound=2e-3)[0] == np.inf
    if not built.any():
        return None
    chain = np.array([a.residue.chain.id for a in heavy])
    is_pep, is_rec = chain == pep, np.isin(chain, list(recs))
    # residue-level interface flag
    t_pep, t_rec = cKDTree(hxyz[is_pep]), cKDTree(hxyz[is_rec])
    near = np.zeros(len(heavy), bool)
    near[is_pep] = np.isfinite(t_rec.query(hxyz[is_pep], distance_upper_bound=IFACE)[0])
    near[is_rec] = np.isfinite(t_pep.query(hxyz[is_rec], distance_upper_bound=IFACE)[0])
    res_iface = defaultdict(bool)
    for a, f in zip(heavy, near):
        res_iface[a.residue] |= bool(f)
    within = exclusions(top, len(atoms))
    tree = cKDTree(hxyz)
    radius = np.array([RADII[a.element.symbol] for a in heavy])
    pairs, seen = [], set()
    for i in np.where(built)[0]:
        for j in tree.query_ball_point(hxyz[i], r=2 * max(RADII.values()) - SEVERE):
            if j == i or hidx[j] in within(hidx[i]):
                continue
            key = (min(i, j), max(i, j))
            if key in seen:
                continue
            d = float(np.linalg.norm(hxyz[i] - hxyz[j]))
            ov = radius[i] + radius[j] - d
            if heavy[i].element.symbol in POLAR and heavy[j].element.symbol in POLAR:
                ov -= HBOND_ALLOW
            if ov >= SEVERE:
                seen.add(key)
                ai, aj = heavy[i], heavy[j]
                iface = res_iface[ai.residue] or (built[j] and res_iface[aj.residue])
                pairs.append(dict(pdb_id=pid,
                                  atom1=f"{ai.residue.chain.id}:{ai.residue.name}{ai.residue.id}:{ai.name}",
                                  atom2=f"{aj.residue.chain.id}:{aj.residue.name}{aj.residue.id}:{aj.name}",
                                  partner="reconstructed" if built[j] else "original",
                                  interface="yes" if iface else "no",
                                  distance=round(d, 2), overlap=round(ov, 2),
                                  category="severe" if ov >= 0.9 else ("moderate" if ov >= 0.5 else "mild"),
                                  lt_2_2A="yes" if d < HARD else "no"))
    n_built = int(built.sum())
    n_built_iface = int(sum(res_iface[heavy[i].residue] for i in np.where(built)[0]))
    return dict(n_built=n_built, n_built_iface=n_built_iface, pairs=pairs)


def main():
    asm = {}
    for f in ("filtered_systems.tsv", "filtered_systems_PPIKB.tsv", "filtered_systems_pepbi.tsv"):
        for r in csv.DictReader(open(SCRAPE / "outputs" / f), delimiter="\t"):
            if r["accepted"] == "Y":
                asm[r["pdb_id"]] = r["assembly_num"]
    merged = {r["pdb_id"]: r for r in csv.DictReader(open(SETS["Merged curated"]), delimiter="\t")}
    cache, all_pairs, report = {}, [], []
    for name, path in SETS.items():
        ids = [r["pdb_id"] for r in csv.DictReader(open(path), delimiter="\t")]
        res = {}
        for pid in ids:
            if pid not in cache:
                cache[pid] = audit(pid, merged[pid], asm[pid])
            if cache[pid]:
                res[pid] = cache[pid]
        P = [p for r in res.values() for p in r["pairs"]]
        if name == "Merged curated":
            all_pairs = P
        nb = sum(r["n_built"] for r in res.values())
        nbi = sum(r["n_built_iface"] for r in res.values())
        def cnt(**kw):
            return sum(all(p[k] == v for k, v in kw.items()) for p in P)
        def ents(**kw):
            return len({p["pdb_id"] for p in P if all(p[k] == v for k, v in kw.items())})
        report.append(f"== {name}: {len(ids)} complexes; {len(res)} with reconstructed heavy atoms "
                      f"({nb} atoms; {nbi} in interface residues, {nb - nbi} elsewhere)")
        report.append(f"Clashes involving reconstructed atoms (overlap >= {SEVERE} A): {len(P)} in {ents()} complexes "
                      f"({1000 * len(P) / max(nb, 1):.1f} per 1000 reconstructed atoms)")
        report.append(f"{'':16s}{'mild 0.4-0.5':>22s}{'moderate 0.5-0.9':>22s}{'severe >=0.9':>22s}")
        for loc, lab in (("yes", "interface"), ("no", "non-interface")):
            for part in ("original", "reconstructed"):
                cells = "".join(f"{cnt(interface=loc, partner=part, category=c):>8d} ({ents(interface=loc, partner=part, category=c):>4d} cx)    "
                                for c in ("mild", "moderate", "severe"))
                report.append(f"  {lab:13s} vs {part[:5]:5s} {cells}")
        report.append(f"  complexes with >=1 severe clash: {ents(category='severe')} "
                      f"(interface {ents(category='severe', interface='yes')}, non-interface {ents(category='severe', interface='no')})")
        report.append(f"  distance < {HARD} A: {cnt(lt_2_2A='yes')} (interface {cnt(lt_2_2A='yes', interface='yes')}); "
                      f"largest overlap {max((p['overlap'] for p in P), default=0):.2f} A")
        report.append("")
    (HERE / "clash_audit.txt").write_text("\n".join(report))
    if all_pairs:
        with open(HERE / "clash_audit_pairs.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, list(all_pairs[0]), delimiter="\t")
            w.writeheader(); w.writerows(sorted(all_pairs, key=lambda p: -p["overlap"]))
    print("\n".join(report))


if __name__ == "__main__":
    main()
