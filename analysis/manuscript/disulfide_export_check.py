"""Check that peptide disulfides survive GenSample structure export (companion to disulfide_audit.py).

For each cyclic_disulfide peptide in the merged curated pool, the fixed CIF is exported with
GenSample's own writer (genSample/modules/export.py::_write_structure). The script checks:
  1. Plain PDB export (link_cifs --format pdb): CONECT records on the peptide SG atoms, and the
     SG-SG bond reconstructed when the PDB is read back with OpenMM.
  2. Protonated export (protonate_cifs, pH 7.0): no thiol HG on bonded cysteines, CONECT in the PDB
     and disulf records in the CIF.
  3. AMBER14 templates: every bonded cysteine matches CYX (NCYX/CCYX at chain termini).
Exported files go to a temporary directory and are deleted afterwards.

Usage:  conda activate pepxpro && python disulfide_export_check.py
Output: disulfide_export_check.txt
"""
import sys
import tempfile
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "genSample"))

from modules.export import _write_structure  # noqa: E402
from openmm.app import ForceField, PDBFile  # noqa: E402
from pdbfixer import PDBFixer  # noqa: E402

SUMMARY = ROOT / "scrape" / "outputs" / "summary_merged.tsv"
FIXED = ROOT / "scrape" / "fixed_cif"
CYX_TEMPLATES = {"CYX", "NCYX", "CCYX"}


def ss_bonds(topology):
    return [(a, b) for a, b in topology.bonds() if a.name == b.name == "SG"]


def main():
    lines = SUMMARY.read_text().splitlines()
    head = lines[0].split("\t")
    rows = [dict(zip(head, l.split("\t"))) for l in lines[1:]]
    cyclic = [(r["pdb_id"], r["peptide"].split(":")[0]) for r in rows
              if r["peptide_topology"] == "cyclic_disulfide"]

    ff = ForceField("amber14-all.xml", "amber14/tip3p.xml")
    checks = Counter()
    per_entry = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for pid, pep in cyclic:
            src = FIXED / f"{pid}.cif"

            # 1. plain PDB export
            fx = PDBFixer(filename=str(src))
            pdb = tmp / f"{pid}.pdb"
            _write_structure(fx.topology, fx.positions, pdb, "pdb")
            text = pdb.read_text().splitlines()
            pep_sg = {l[6:11].strip() for l in text
                      if l.startswith("ATOM") and l[12:16].strip() == "SG" and l[21] == pep}
            conect = any(l.startswith("CONECT") and l[6:11].strip() in pep_sg for l in text)
            reread = any(a.residue.chain.id == b.residue.chain.id == pep
                         for a, b in ss_bonds(PDBFile(str(pdb)).topology))

            # 2. protonated export
            fx = PDBFixer(filename=str(src))
            fx.addMissingHydrogens(7.0)
            bonded = {x.residue for bond in ss_bonds(fx.topology) for x in bond}
            no_hg = all("HG" not in {a.name for a in r.atoms()} for r in bonded)
            pdb_h, cif_h = tmp / f"{pid}_H.pdb", tmp / f"{pid}_H.cif"
            _write_structure(fx.topology, fx.positions, pdb_h, "pdb")
            _write_structure(fx.topology, fx.positions, cif_h, "cif")
            conect_h = any(l.startswith("CONECT") for l in pdb_h.read_text().splitlines())
            cif_bond_h = "disulf" in cif_h.read_text()

            # 3. AMBER14 templates of bonded cysteines (all chains)
            templates = ff.getMatchingTemplates(fx.topology)
            pep_t = Counter(t.name for r, t in zip(fx.topology.residues(), templates)
                            if r in bonded and r.chain.id == pep)
            all_t = Counter(t.name for r, t in zip(fx.topology.residues(), templates) if r in bonded)
            cyx_ok = set(all_t) <= CYX_TEMPLATES

            for k, v in [("pdb_conect", conect), ("pdb_reread_bond", reread), ("prot_no_HG", no_hg),
                         ("prot_pdb_conect", conect_h), ("prot_cif_disulf", cif_bond_h),
                         ("cyx_templates", cyx_ok)]:
                checks[k] += bool(v)
            per_entry.append(f"  {pid} chain {pep}: peptide templates {dict(pep_t)}; "
                             f"all bonded {dict(all_t)}")

    n = len(cyclic)
    out = [
        f"Cyclic disulfide peptides checked (merged curated pool): {n}",
        f"Plain PDB export: CONECT on peptide SG atoms           {checks['pdb_conect']}/{n}",
        f"Plain PDB export: SG-SG bond rebuilt when read back    {checks['pdb_reread_bond']}/{n}",
        f"Protonated (pH 7.0): no HG on bonded cysteines         {checks['prot_no_HG']}/{n}",
        f"Protonated PDB export: CONECT records present          {checks['prot_pdb_conect']}/{n}",
        f"Protonated CIF export: disulf records present          {checks['prot_cif_disulf']}/{n}",
        f"AMBER14 templates of bonded Cys in CYX/NCYX/CCYX      {checks['cyx_templates']}/{n}",
        "", "Templates per entry:", *per_entry,
    ]
    (HERE / "disulfide_export_check.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
