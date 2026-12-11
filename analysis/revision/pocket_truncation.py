"""Check for artificially truncated binding pockets in Benchmark v1 (Reviewer 2, Major 4).

For each v1 complex, every downloaded RCSB biological assembly of the entry (pdb_cache/<id>-<n>.cif,
not only the one selected by Scrape) that CONTAINS the exported peptide is compared with the exported
structure (assemblies built from other copies of the complex are crystal neighbours, reported apart):
  - chains of the exported complex are recognised by coordinate matching (deposited atoms keep
    their coordinates);
  - every other protein chain is a "removed chain"; its minimum heavy-atom distance to the peptide
    is computed, and the number of its residues within 8 A of the peptide.
Thresholds: <= 4.0 A would be a contact (should not exist after Scrape); 4-8 A = second-shell chain
that could shape the pocket without touching the peptide.
Removed non-polymer, non-water groups (ligands/cofactors) within 4.0 A of the peptide are also listed.

Usage:  conda activate pepxpro && python pocket_truncation.py
Outputs: pocket_truncation.txt (summary), pocket_truncation.tsv (one row per flagged chain/ligand)
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRAPE = ROOT / "scrape"
SHELL = 8.0
CONTACT = 4.0
WATER = {"HOH", "WAT", "DOD", "H2O"}


def as_list(d, k):
    v = d.get(k, [])
    return v if isinstance(v, list) else [v]


def read_atoms(path):
    d = MMCIF2Dict(str(path))
    g = lambda k: as_list(d, f"_atom_site.{k}")
    model = g("pdbx_PDB_model_num")
    rows = []
    for i, x in enumerate(g("Cartn_x")):
        if model and model[i] not in ("1", "?", "."):
            continue
        el = g("type_symbol")[i].upper()
        if el in ("H", "D"):
            continue
        rows.append(dict(group=g("group_PDB")[i], chain=g("auth_asym_id")[i], comp=g("label_comp_id")[i],
                         res=g("auth_seq_id")[i], atom=g("label_atom_id")[i],
                         xyz=(float(x), float(g("Cartn_y")[i]), float(g("Cartn_z")[i]))))
    return rows


def main():
    merged = {r["pdb_id"]: r for r in csv.DictReader(open(SCRAPE / "outputs" / "summary_merged.tsv"), delimiter="\t")}
    ids = [r["pdb_id"] for r in csv.DictReader(open(ROOT / "pepxpro_benchmark" / "v1" / "sample.tsv"), delimiter="\t")]
    assembly = {}
    for f in ("filtered_systems.tsv", "filtered_systems_PPIKB.tsv", "filtered_systems_pepbi.tsv"):
        for r in csv.DictReader(open(SCRAPE / "outputs" / f), delimiter="\t"):
            if r["accepted"] == "Y":
                assembly[r["pdb_id"]] = r["assembly_num"]
    flagged, per_entry, crystal_nb = [], {}, {}
    for pid in ids:
        e = merged[pid]
        pep = e["peptide"].split(":")[0]
        fixed = read_atoms(SCRAPE / "fixed_cif" / f"{pid}.cif")
        fx_xyz = np.array([a["xyz"] for a in fixed])
        fx_tree = cKDTree(fx_xyz)
        pep_all = np.array([a["xyz"] for a in fixed if a["chain"] == pep])
        asm_sel = SCRAPE / "pdb_cache" / f"{pid}-{assembly[pid]}.cif"
        sel_tree = cKDTree(np.array([a["xyz"] for a in read_atoms(asm_sel)]))
        deposited = sel_tree.query(pep_all, distance_upper_bound=2e-3)[0] < np.inf
        pep_xyz = pep_all[deposited]          # deposited peptide atoms only
        pep_tree = cKDTree(pep_xyz)
        n_removed_shell, n_removed_contact, n_lig = 0, 0, 0
        seen_chain_keys = set()
        for asm in sorted(SCRAPE.joinpath("pdb_cache").glob(f"{pid}-*.cif")):
            atoms = read_atoms(asm)
            a_xyz = np.array([a["xyz"] for a in atoms])
            contains_pep = np.mean(cKDTree(a_xyz).query(pep_xyz, distance_upper_bound=2e-3)[0] < np.inf) >= 0.9
            if not contains_pep:
                ax_tree = cKDTree(a_xyz)
                dmin_x = float(ax_tree.query(pep_xyz, k=1)[0].min())
                if dmin_x <= SHELL:
                    crystal_nb[pid] = min(crystal_nb.get(pid, 99), dmin_x)
                continue
            by_chain = defaultdict(list)
            for a in atoms:
                by_chain[a["chain"]].append(a)
            for ch, al in by_chain.items():
                xyz = np.array([a["xyz"] for a in al])
                matched = np.mean(fx_tree.query(xyz, distance_upper_bound=2e-3)[0] < np.inf)
                is_protein = any(a["atom"] == "CA" and a["group"] == "ATOM" for a in al)
                if is_protein:
                    if matched >= 0.5:
                        continue  # chain is part of the exported complex
                    dmin = float(pep_tree.query(xyz, k=1)[0].min())
                    if dmin > SHELL:
                        continue
                    key = (ch, round(dmin, 2))
                    if key in seen_chain_keys:
                        continue  # same chain/copy seen in another assembly
                    seen_chain_keys.add(key)
                    near_res = {(a["chain"], a["res"]) for a, dd in zip(al, pep_tree.query(xyz, k=1)[0]) if dd <= SHELL}
                    n_removed_contact += dmin <= CONTACT
                    n_removed_shell += CONTACT < dmin <= SHELL
                    flagged.append(dict(pdb_id=pid, assembly=asm.stem.split("-")[-1], kind="protein chain", chain=ch,
                                        residues=len({a["res"] for a in al if a["atom"] == "CA"}),
                                        min_dist_to_peptide=round(dmin, 2), residues_within_8A=len(near_res),
                                        label="contact (<=4 A)" if dmin <= CONTACT else "second shell (4-8 A)"))
                else:
                    groups = defaultdict(list)
                    for a in al:
                        if a["comp"] in WATER or a["group"] == "ATOM":
                            continue
                        groups[(a["comp"], a["res"])].append(a["xyz"])
                    for (comp, res), gx in groups.items():
                        gx = np.array(gx)
                        if np.mean(fx_tree.query(gx, distance_upper_bound=2e-3)[0] < np.inf) >= 0.5:
                            continue  # kept (whitelisted ion)
                        dmin = float(pep_tree.query(gx, k=1)[0].min())
                        key = (ch, comp, res, round(dmin, 2))
                        if dmin <= CONTACT and key not in seen_chain_keys:
                            seen_chain_keys.add(key)
                            n_lig += 1
                            flagged.append(dict(pdb_id=pid, assembly=asm.stem.split("-")[-1], kind=f"ligand {comp}",
                                                chain=ch, residues=1, min_dist_to_peptide=round(dmin, 2),
                                                residues_within_8A="", label="removed ligand in contact (<=4 A)"))
        per_entry[pid] = (n_removed_contact, n_removed_shell, n_lig)

    E = per_entry
    lines = [
        f"Benchmark v1: {len(ids)} complexes; all downloaded biological assemblies checked",
        f"Removed protein chains in contact with the peptide (<= {CONTACT} A): "
        f"{sum(v[0] for v in E.values())} chains in {sum(v[0] > 0 for v in E.values())} complexes",
        f"Removed protein chains in the second shell ({CONTACT}-{SHELL} A): "
        f"{sum(v[1] for v in E.values())} chains in {sum(v[1] > 0 for v in E.values())} complexes",
        f"Complexes with no removed protein chain within {SHELL} A of the peptide: {sum(v[0] == 0 and v[1] == 0 for v in E.values())}",
        f"Removed ligands/cofactors (non-water, non-whitelisted) within {CONTACT} A of the peptide: "
        f"{sum(v[2] for v in E.values())} in {sum(v[2] > 0 for v in E.values())} complexes",
        f"(Reference) complexes whose peptide lies within {SHELL} A of another copy of the complex in a different "
        f"assembly (crystal neighbour, not part of the biological assembly): {len(crystal_nb)}",
        "", "Flagged (assemblies containing the exported peptide; distances from deposited peptide atoms):",
    ] + [f"  {f['pdb_id']} asm{f['assembly']} {f['kind']} {f['chain']} ({f['residues']} res): "
         f"min {f['min_dist_to_peptide']} A, {f['residues_within_8A']} residues within 8 A -> {f['label']}" for f in flagged]
    (HERE / "pocket_truncation.txt").write_text("\n".join(lines) + "\n")
    if flagged:
        with open(HERE / "pocket_truncation.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, list(flagged[0]), delimiter="\t")
            w.writeheader(); w.writerows(flagged)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
