"""Quick statistics requested by the PLOS ONE reviewers (curated 708/900 pools and Benchmark v1).

Writes quick_stats.txt and reconstructed_residues.tsv next to this script.
Usage: python quick_stats.py   (pepxpro env, run from anywhere)
"""
import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "scrape"))
from modules.download import parse_temperature, _MER_PAT  # noqa: E402

OUT = HERE / "quick_stats.txt"
lines = []


def log(s=""):
    print(s)
    lines.append(s)


def load(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


pdbbind = load(ROOT / "scrape/outputs/summary.tsv")
merged = load(ROOT / "scrape/outputs/summary_merged.tsv")
v1 = load(ROOT / "pepxpro_benchmark/v1/sample.tsv")
quality = load(ROOT / "pepxpro_benchmark/v1/pool_quality.tsv")
nonred = load(ROOT / "pepxpro_benchmark/v1/pool_redundancy.tsv")
M = {r["pdb_id"]: r for r in merged}
SETS = [("PDBbind curated", pdbbind), ("Merged curated", merged), ("Benchmark v1", v1)]


def pct(n, d):
    return f"{n}/{d} ({100 * n / d:.1f}%)"


# --- temperature imputation: re-parse the PDBbind index comments (no imputation flag is stored) ---
temp_found = {}
for line in open(ROOT / "scrape/inputs/INDEX_general_PL.2020R1.lst", encoding="ascii"):
    if line.startswith("#") or not _MER_PAT.search(line):
        continue
    comment = line[line.find("//"):] if "//" in line else ""
    temp_found[line.split()[0].lower()] = parse_temperature(comment) is not None


def source(r):
    return M.get(r["pdb_id"], r).get("ext_source") or "PDBbind"


def imputed(r):
    src = source(r)
    if src == "PDBbind":
        return not temp_found.get(r["pdb_id"], False)
    if src == "PPIKB":          # PPIKB has no temperature column -> 300 K fallback for every entry
        return True
    return False                # PEPBI reports dG directly from ITC (temperature already included)


log("== Affinity type, temperature, topology, NMR")
for name, rows in SETS:
    n = len(rows)
    bt = Counter(M.get(r["pdb_id"], r)["binding_type"].lower() for r in rows)
    src = Counter(source(r) for r in rows)
    topo = Counter(M.get(r["pdb_id"], r).get("peptide_topology", "linear") for r in rows)
    nmr = sum(M.get(r["pdb_id"], r)["resolution"] in ("", "NA", "NMR") for r in rows)
    imp = sum(imputed(r) for r in rows)
    log(f"{name} (n={n})")
    log(f"  sources: {dict(src)}")
    log(f"  Kd: {pct(bt.get('kd', 0), n)} | Ki: {pct(bt.get('ki', 0), n)}")
    log(f"  default 300 K used: {pct(imp, n)}")
    log(f"  cyclic_disulfide: {pct(topo.get('cyclic_disulfide', 0), n)}")
    log(f"  no resolution (NMR or other): {pct(nmr, n)}")

# --- reconstructed residues ---
log("\n== Reconstructed (PDBFixer-added) residues")
rec_rows = []
for name, rows in SETS:
    pa = np.array([int(M.get(r["pdb_id"], r)["peptide_added"] or 0) for r in rows])
    ra = np.array([int(M.get(r["pdb_id"], r)["receptor_added"] or 0) for r in rows])
    anyadd = (pa > 0) | (ra > 0)
    log(f"{name} (n={len(rows)}): any residue added {pct(int(anyadd.sum()), len(rows))}; "
        f"peptide {pct(int((pa > 0).sum()), len(rows))}; receptor {pct(int((ra > 0).sum()), len(rows))}")
    for lab, a in (("peptide", pa), ("receptor", ra)):
        nz = a[a > 0]
        if len(nz):
            log(f"   {lab} added | among affected: median {np.median(nz):.0f}, max {nz.max()}, "
                f"dist {dict(sorted(Counter(np.minimum(nz, 11)).items()))} (11 = 11+)")
    if name != "PDBbind curated":
        for r, p_, r_ in zip(rows, pa, ra):
            rec_rows.append({"set": name, "pdb_id": r["pdb_id"], "peptide_added": p_, "receptor_added": r_})
with open(HERE / "reconstructed_residues.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, ["set", "pdb_id", "peptide_added", "receptor_added"], delimiter="\t")
    w.writeheader()
    w.writerows(rec_rows)

# --- disulfide preserved in fixed CIFs ---
log("\n== Intrapeptide disulfides in exported structures (SG-SG < 2.5 A)")
cyc = [r["pdb_id"] for r in merged if r.get("peptide_topology") == "cyclic_disulfide"]
ok = 0
for pid in cyc:
    d = MMCIF2Dict(str(ROOT / "scrape/fixed_cif" / f"{pid}.cif"))
    pep = M[pid]["peptide"].split(":")[0]
    sg = np.array([[float(d[f"_atom_site.Cartn_{k}"][i]) for k in "xyz"]
                   for i, (a, c) in enumerate(zip(d["_atom_site.label_atom_id"], d["_atom_site.auth_asym_id"]))
                   if a == "SG" and c == pep])
    if len(sg) >= 2:
        dist = np.linalg.norm(sg[:, None] - sg[None], axis=-1)
        np.fill_diagonal(dist, 9)
        ok += dist.min() < 2.5
log(f"cyclic entries with an SG-SG pair < 2.5 A in fixed CIF: {ok}/{len(cyc)}")

# --- immune complexes along the v1 pipeline ---
log("\n== Immune receptors through the Benchmark v1 pipeline")
for name, rows in (("Merged curated", merged), ("Eligible (single-chain)", quality),
                   ("Non-redundant", nonred), ("Benchmark v1", v1)):
    c = Counter(M[r["pdb_id"]]["receptor_func_class"] for r in rows)
    log(f"  {name:<24} n={len(rows):<4} immune={c.get('immune', 0)}")
imm = [r for r in merged if r["receptor_func_class"] == "immune"]
nch = Counter(len(r["receptor"].split(":")[0].split(",")) if ":" in r["receptor"] else -1 for r in imm)
log(f"  receptor chain counts among curated immune entries: {dict(nch)}")

OUT.write_text("\n".join(lines) + "\n")
