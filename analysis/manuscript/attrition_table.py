"""Attrition of entries through the Scrape curation filters (Reviewer 1, Major 4) -> S4 Table.

Counts are reconstructed from the pipeline's own inputs and outputs, with no re-run:
  - PDBbind: INDEX_general_PL.2020R1.lst parsed with modules.download (as 01_download.py does),
    peptide_entries.tsv (step1_reject) and filtered_systems.tsv (reject_reason).
  - PPIKB / PEPBI: raw files normalized with scripts/04_external.py functions and saved column
    maps, deduplicated as 04_external.py does, then filtered_systems_<name>.tsv.
Every structural rejection is the first failed check, in the order in which
filter.py::_check_assembly / build_fixed_cif applies them.

Usage:  conda activate pepxpro && python attrition_table.py
Outputs: attrition_table.tsv, attrition_table.txt
"""
import csv
import importlib.util
import json
import re
import sys
from collections import Counter, OrderedDict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRAPE = ROOT / "scrape"
OUT = SCRAPE / "outputs"
sys.path.insert(0, str(SCRAPE))
from modules.download import _MER_PAT, parse_binding  # noqa: E402

spec = importlib.util.spec_from_file_location("ext", SCRAPE / "scripts" / "04_external.py")
ext = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ext)

# Structural filters in pipeline order: (label, regex on reject_reason)
STRUCT_STEPS = [
    ("No valid peptide chain (length heuristic)",
     r"No assembly contains a peptide candidate|No protein chains in assembly|No protein chain with <=|Peptide chain has only 1 residue"),
    ("Non-standard peptide residue (not in AMBER14)",
     r"Peptide chain .* PDBFixer loaded only|Non-AMBER14 residues in peptide"),
    ("No receptor chain within 4.0 Å of the peptide", r"No receptor chains within"),
    ("Non-standard receptor residue (not in AMBER14)", r"Non-AMBER14 residues in receptor"),
    ("Receptor chain gap > 10 residues", r"Receptor chain .* has a gap of"),
    ("Terminal cap at interface or peptide-receptor covalent continuity",
     r"cap at peptide interface|terminus bonded to receptor"),
    ("PDBFixer/structure preparation failure",
     r"PDBFixer load error|PDBFixer reload error|Position extraction error|addMissingAtoms error|CIF write error|Non-AMBER14 residues added by PDBFixer"),
    ("Unfilled backbone gap (Cα-Cα > 5 Å)", r"Unfilled backbone gap"),
    ("Peptide length > 30 residues", r"exceeds quality cutoff"),
]


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def struct_counts(filtered_tsv):
    rows = read_tsv(filtered_tsv)
    c = Counter()
    unmatched = []
    for r in rows:
        if r["accepted"] == "Y":
            continue
        reason = r["reject_reason"]
        # "Unfilled backbone gap" is reported inside "Fixed CIF build failed: ..."; check it first
        for label, pat in reversed(STRUCT_STEPS) if "Unfilled backbone gap" in reason else STRUCT_STEPS:
            if re.search(pat, reason):
                c[label] += 1
                break
        else:
            unmatched.append(reason)
    accepted = sum(r["accepted"] == "Y" for r in rows)
    return len(rows), c, accepted, unmatched


def pdbbind():
    idx = SCRAPE / "inputs" / "INDEX_general_PL.2020R1.lst"
    total, nmer = 0, []
    for line in open(idx, encoding="ascii"):
        if line.startswith("#") or not line.strip():
            continue
        total += 1
        if _MER_PAT.search(line):
            nmer.append(line.split())
    ic50 = sum(1 for p in nmer if p[3].upper().startswith("IC50"))
    kdki_exact = sum(1 for p in nmer if (b := parse_binding(p[3])) and b[0] in ("Kd", "Ki"))
    other = len(nmer) - ic50 - kdki_exact
    entries = read_tsv(OUT / "peptide_entries.tsv")
    assert len(entries) == kdki_exact, (len(entries), kdki_exact)
    covalent = sum(1 for e in entries if e["step1_reject"])
    n_in, sc, acc, unm = struct_counts(OUT / "filtered_systems.tsv")
    assert n_in == kdki_exact - covalent
    pre = OrderedDict([
        ("Original records", total),
        ("Peptide entries (N-mer annotation)", len(nmer)),
        ("  removed: IC50 or other non-Kd/Ki affinity type (EC50, Ka, pKd)", -ic50),
        ("  removed: inexact Kd/Ki (inequality or approximate) or no binding data", -other),
        ("  removed: PDB ID already among PDBbind (or PPIKB) peptide entries", 0),
        ("  removed: repeated records of the same PDB ID", 0),
        ("  removed: covalent complex (index annotation)", -covalent),
        ("Candidate structures entering structural filters", n_in),
    ])
    return pre, sc, acc, unm


def external(name, xlsx, colmap_json, existing_ids):
    raw = ext._load_file(xlsx)
    colmap = json.load(open(colmap_json))
    invalid, noaff, othertype, valid = 0, 0, 0, []
    for r in raw:
        pid = str(r.get(colmap["pdb_id"], "")).strip().lower()
        if not re.match(r"^[a-z0-9]{4}$", pid):
            invalid += 1
            continue
        dg, btype, _ = ext._compute_dg(r, colmap, ext.DEFAULT_TEMP_K)
        if dg == "NA":
            aff = str(r.get(colmap.get("dg_exp") or "", "")).strip().upper()
            if re.match(r"(IC50|EC50|KA|PKD)\b", aff):
                othertype += 1
            else:
                noaff += 1
            continue
        valid.append(pid)
    dup = [p for p in valid if p in existing_ids]
    new = [p for p in valid if p not in existing_ids]
    uniq = len(set(new))
    n_in, sc, acc, unm = struct_counts(OUT / f"filtered_systems_{name}.tsv")
    assert n_in == uniq, (name, n_in, uniq)
    assert len(new) == len(read_tsv(OUT / f"peptide_entries_{name}.tsv")), (name, len(new))
    pre = OrderedDict([
        ("Original records", len(raw)),
        ("Peptide entries (N-mer annotation)", None),
        ("  removed: IC50 or other non-Kd/Ki affinity type (EC50, Ka, pKd)", -othertype),
        ("  removed: inexact Kd/Ki (inequality or approximate) or no binding data", -(invalid + noaff)),
        ("  removed: PDB ID already among PDBbind (or PPIKB) peptide entries", -len(dup)),
        ("  removed: repeated records of the same PDB ID", -(len(new) - uniq)),
        ("  removed: covalent complex (index annotation)", None),
        ("Candidate structures entering structural filters", n_in),
    ])
    return pre, sc, acc, unm, dict(invalid=invalid, noaff=noaff, other_affinity_type=othertype, dup_records=len(dup), dup_ids=len(set(dup)))


def main():
    pdbbind_ids = {r["pdb_id"] for r in read_tsv(OUT / "peptide_entries.tsv")} | \
                  {r["pdb_id"] for r in read_tsv(OUT / "summary.tsv")}
    ppikb_ids = {r["pdb_id"] for r in read_tsv(OUT / "summary_PPIKB.tsv")}
    cols = OrderedDict()
    cols["PDBbind"] = pdbbind()
    ex = SCRAPE / "inputs" / "external"
    cols["PPIKB"] = external("PPIKB", ex / "PPIKB" / "Affinity_Dataset_branch.xlsx", ex / "PPIKB_colmap.json", pdbbind_ids)
    cols["PEPBI"] = external("pepbi", ex / "PEPBI.xlsx", ex / "pepbi_colmap.json", pdbbind_ids | ppikb_ids)

    labels = list(cols["PDBbind"][0])
    labels += ["  removed: " + l for l, _ in STRUCT_STEPS] + ["Curated complexes"]
    table = OrderedDict((l, OrderedDict()) for l in labels)
    for name, c in cols.items():
        pre, sc, acc, unm = c[:4]
        for k in labels:
            if k in pre:
                table[k][name] = pre[k]
        for l, _ in STRUCT_STEPS:
            table["  removed: " + l][name] = -sc.get(l, 0)
        table["Curated complexes"][name] = acc
        n_in = pre["Candidate structures entering structural filters"]
        assert n_in - sum(sc.values()) == acc and not unm, (name, unm[:5])
    total_curated = sum(table["Curated complexes"].values())

    with open(HERE / "attrition_table.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["step"] + list(cols))
        for l, v in table.items():
            w.writerow([l.strip()] + ["" if v.get(n) is None else v.get(n) for n in cols])
    lines = [f"{'step':78s}" + "".join(f"{n:>10s}" for n in cols)]
    for l, v in table.items():
        lines.append(f"{l:78s}" + "".join(f"{'-' if v.get(n) is None else v.get(n):>10}" for n in cols))
    lines.append(f"\nMerged curated pool: {total_curated}")
    for name in ("PPIKB", "PEPBI"):
        lines.append(f"{name} details: {cols[name][4]}")
    (HERE / "attrition_table.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
