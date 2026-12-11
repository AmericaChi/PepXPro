"""PRODIGY (prodigy-prot 2.5.1) on the exported structures of the 900 curated complexes.
Exploratory analysis for Reviewer 2 Major 8 (not part of the pipeline; temporary).
Peptide chain vs receptor chain(s) from summary_merged.tsv; structure = scrape/fixed_cif/{pdb}.cif.
Non-standard residues (caps etc.) are removed before prediction and counted.
Usage: PYTHONPATH=_pylib python run_prodigy.py [pdb ...]   -> prodigy_900.tsv
"""
import csv, sys, logging
from pathlib import Path
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from prodigy_prot.modules.parsers import validate_structure, FORCEFIELD_RESNAMES
from prodigy_prot.modules.prodigy import Prodigy
logging.disable(logging.WARNING)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
merged = {r["pdb_id"]: r for r in csv.DictReader(open(ROOT / "scrape/outputs/summary_merged.tsv"), delimiter="\t")}
ids = sys.argv[1:] or list(merged)
out = []
for pid in ids:
    m = merged[pid]
    pep = m["peptide"].split(":")[0]; recs = list(m["receptor"].split(":")[0])
    rec = dict(pdb_id=pid, dG_exp=float(m["dG_kcal_mol"]), pep_chain=pep, rec_chains="".join(recs))
    try:
        s = MMCIFParser(QUIET=True).get_structure(pid, str(ROOT / "scrape/fixed_cif" / f"{pid}.cif"))
        model = s[0]
        for ch in list(model):
            if ch.id not in recs + [pep]:
                model.detach_child(ch.id)
        removed = 0
        for res in list(model.get_residues()):
            name = FORCEFIELD_RESNAMES.get(res.resname, res.resname)
            if res.id[0] == " " and not is_aa(name, standard=True):
                res.parent.detach_child(res.id); removed += 1
        for m_ in validate_structure(s, selection=[pep, ",".join(recs)]):
            p = Prodigy(m_, name=pid, selection=[pep, ",".join(recs)], temp=25.0)
            p.predict()
            d = p.as_dict()
        rec.update(dG_prodigy=round(d["ba_val"], 3), ICs=d["ICs"], nis_a=round(d["nis_a"], 2),
                   nis_c=round(d["nis_c"], 2), removed_nonstd=removed, error="")
    except Exception as e:
        rec.update(dG_prodigy="", ICs="", nis_a="", nis_c="", removed_nonstd="", error=str(e)[:120])
    out.append(rec)
    print(pid, rec.get("dG_exp"), rec.get("dG_prodigy"), rec.get("ICs"), rec["error"], flush=True)
if not sys.argv[1:]:
    with open(HERE / "prodigy_900.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
