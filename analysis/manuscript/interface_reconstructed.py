"""Interface involvement of PDBFixer-reconstructed residues (Reviewer 1 Major 3 / Reviewer 2 Major 2).

A residue is "reconstructed" when its CA atom is absent from the RCSB assembly file used as pipeline
input (the whole residue was built by PDBFixer). Residues present in the input but missing some
heavy atoms are "completed" (only side-chain/terminal atoms built). Atoms are matched by coordinates:
PDBFixer keeps deposited coordinates unchanged.

Contacts use the n_contacts definition of the pipeline (filter.py): heavy atoms within 4.5 A of any
heavy atom of the partner (peptide atoms vs receptor, and receptor atoms vs peptide).

Usage:  conda activate pepxpro && python interface_reconstructed.py
Outputs: interface_reconstructed.txt (summary), interface_reconstructed_residues.tsv (one row per
         reconstructed or completed residue).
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
CUT = 4.5
SETS = {
    "Benchmark v1": ROOT / "pepxpro_benchmark" / "v1" / "sample.tsv",
    "Merged curated": SCRAPE / "outputs" / "summary_merged.tsv",
}


def as_list(d, k):
    v = d.get(k, [])
    return v if isinstance(v, list) else [v]


def heavy_atoms(cif):
    d = MMCIF2Dict(str(cif))
    cols = {k: as_list(d, f"_atom_site.{k}") for k in
            ("auth_asym_id", "label_asym_id", "label_seq_id", "auth_seq_id", "label_comp_id",
             "label_atom_id", "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z")}
    out = []
    for i in range(len(cols["Cartn_x"])):
        if cols["type_symbol"][i].upper() in ("H", "D"):
            continue
        out.append(dict(chain=cols["auth_asym_id"][i], res=cols["label_seq_id"][i] if cols["label_seq_id"][i] not in ("?", ".") else cols["auth_seq_id"][i],
                        comp=cols["label_comp_id"][i], atom=cols["label_atom_id"][i],
                        xyz=(float(cols["Cartn_x"][i]), float(cols["Cartn_y"][i]), float(cols["Cartn_z"][i]))))
    return out


def main():
    assembly = {}
    for f in ("filtered_systems.tsv", "filtered_systems_PPIKB.tsv", "filtered_systems_pepbi.tsv"):
        for r in csv.DictReader(open(SCRAPE / "outputs" / f), delimiter="\t"):
            if r["accepted"] == "Y":
                assembly[r["pdb_id"]] = r["assembly_num"]
    merged = {r["pdb_id"]: r for r in csv.DictReader(open(SETS["Merged curated"]), delimiter="\t")}

    report, residue_rows = [], []
    for set_name, path in SETS.items():
        ids = [r["pdb_id"] for r in csv.DictReader(open(path), delimiter="\t")]
        agg = defaultdict(int)
        per_entry = []
        for pid in ids:
            m = merged[pid]
            if int(m["peptide_added"] or 0) == 0 and int(m["receptor_added"] or 0) == 0:
                continue
            pep = m["peptide"].split(":")[0]
            recs = set(m["receptor"].split(":")[0])
            atoms = [a for a in heavy_atoms(SCRAPE / "fixed_cif" / f"{pid}.cif") if a["chain"] in recs | {pep}]
            inp = np.array([a["xyz"] for a in heavy_atoms(SCRAPE / "pdb_cache" / f"{pid}-{assembly[pid]}.cif")])
            tree_in = cKDTree(inp)
            built = tree_in.query(np.array([a["xyz"] for a in atoms]), distance_upper_bound=2e-3)[0] == np.inf

            xyz = np.array([a["xyz"] for a in atoms])
            is_pep = np.array([a["chain"] == pep for a in atoms])
            t_pep, t_rec = cKDTree(xyz[is_pep]), cKDTree(xyz[~is_pep])
            # atom is in contact if any partner heavy atom within CUT
            contact = np.zeros(len(atoms), bool)
            contact[is_pep] = np.isfinite(t_rec.query(xyz[is_pep], distance_upper_bound=CUT)[0])
            contact[~is_pep] = np.isfinite(t_pep.query(xyz[~is_pep], distance_upper_bound=CUT)[0])

            res = defaultdict(lambda: dict(n=0, built=0, contacts=0, ca_built=False, comp=""))
            for a, b, c in zip(atoms, built, contact):
                k = (a["chain"], a["res"])
                r = res[k]
                r["n"] += 1; r["built"] += int(b); r["contacts"] += int(c); r["comp"] = a["comp"]
                if a["atom"] == "CA" and b:
                    r["ca_built"] = True

            pep_res = [(k, v) for k, v in res.items() if k[0] == pep]
            pep_total = sum(v["contacts"] for _, v in pep_res)
            ranked = sorted(pep_res, key=lambda kv: -kv[1]["contacts"])
            top3 = {k for k, v in ranked[:3] if v["contacts"] > 0}
            e = dict(pid=pid, pep_recon=0, pep_recon_iface=0, pep_recon_contacts=0, pep_total=pep_total,
                     pep_recon_top3=0, rec_recon=0, rec_recon_iface=0, pep_completed_iface=0)
            for k, v in res.items():
                kind = "reconstructed" if v["ca_built"] else ("completed" if v["built"] else None)
                if kind is None:
                    continue
                side = "peptide" if k[0] == pep else "receptor"
                residue_rows.append(dict(set=set_name, pdb_id=pid, side=side, chain=k[0], residue=k[1], comp=v["comp"],
                                         kind=kind, heavy_atoms=v["n"], built_atoms=v["built"], contact_atoms=v["contacts"]))
                if side == "peptide" and kind == "reconstructed":
                    e["pep_recon"] += 1; e["pep_recon_contacts"] += v["contacts"]
                    e["pep_recon_iface"] += int(v["contacts"] > 0); e["pep_recon_top3"] += int(k in top3)
                elif side == "peptide" and kind == "completed":
                    e["pep_completed_iface"] += int(v["contacts"] > 0)
                elif side == "receptor" and kind == "reconstructed":
                    e["rec_recon"] += 1; e["rec_recon_iface"] += int(v["contacts"] > 0)
            per_entry.append(e)

        E = per_entry
        pr = sum(e["pep_recon"] for e in E)
        pr_if = sum(e["pep_recon_iface"] for e in E)
        rr = sum(e["rec_recon"] for e in E)
        rr_if = sum(e["rec_recon_iface"] for e in E)
        tot = sum(e["pep_total"] for e in E if e["pep_recon"])
        rc = sum(e["pep_recon_contacts"] for e in E)
        frac = [e["pep_recon_contacts"] / e["pep_total"] for e in E if e["pep_recon"] and e["pep_total"]]
        report += [
            f"== {set_name}: {len(ids)} complexes; {len(E)} with >=1 reconstructed residue",
            f"Peptide reconstructed residues: {pr} in {sum(e['pep_recon']>0 for e in E)} complexes; "
            f"at the interface (>=1 heavy atom within {CUT} A of receptor): {pr_if} ({100*pr_if/max(pr,1):.1f}%)",
            f"  Share of peptide contact atoms contributed by reconstructed residues (complexes with peptide reconstruction): "
            f"{rc}/{tot} ({100*rc/max(tot,1):.1f}%); per complex median {100*np.median(frac):.1f}%, max {100*max(frac):.1f}%" if frac else "  -",
            f"  Complexes where a reconstructed residue is among the 3 most-contacting peptide residues: "
            f"{sum(e['pep_recon_top3']>0 for e in E)}/{sum(e['pep_recon']>0 for e in E)}",
            f"  Complexes with >=1 reconstructed peptide residue at the interface: {sum(e['pep_recon_iface']>0 for e in E)}",
            f"Receptor reconstructed residues: {rr} in {sum(e['rec_recon']>0 for e in E)} complexes; at the interface "
            f"(within {CUT} A of peptide): {rr_if} ({100*rr_if/max(rr,1):.1f}%) in {sum(e['rec_recon_iface']>0 for e in E)} complexes",
            "",
        ]
    (HERE / "interface_reconstructed.txt").write_text("\n".join(report))
    with open(HERE / "interface_reconstructed_residues.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(residue_rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(residue_rows)
    print("\n".join(report))


if __name__ == "__main__":
    main()
