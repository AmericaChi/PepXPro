"""Audit of peptide disulfide bonds in the curated pool (Reviewer request).

For every curated entry whose peptide contains a cysteine, this script checks three things.
  1. Topology. It lists the disulfide bonds explicitly written to the exported (fixed) CIF
     (_struct_conn conn_type_id = disulf) that involve the peptide, both intra-peptide and
     peptide-receptor, and reports the SG-SG distance of each bond.
  2. Multiple bridges. It counts all peptide disulfides per entry, not just the first one.
  3. Agreement with the deposited annotation. It maps each peptide cysteine back to its deposited
     residue (auth chain / auth_seq_id / ins code) by matching SG coordinates against the RCSB
     assembly file used as pipeline input. It then compares against the disulf records in the
     deposited entry mmCIF (asymmetric unit, downloaded from RCSB into a cache).
  It also lists unbonded SG-SG pairs closer than 3.0 A, and SG atoms modeled by PDBFixer.

Usage:  conda activate pepxpro && python disulfide_audit.py
Outputs: disulfide_audit.tsv (one row per entry) and disulfide_audit.txt (summary).
"""
import gzip
import re
import urllib.request
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRAPE = ROOT / "scrape"
FIXED = SCRAPE / "fixed_cif"
CACHE = SCRAPE / "pdb_cache"
DEPO = HERE / "deposited_cif_cache"   # deposited entry mmCIFs (RCSB, CC0); git-ignored with reports/
SUMMARY = SCRAPE / "outputs" / "summary_merged.tsv"
FILTERED = [SCRAPE / "outputs" / f for f in
            ("filtered_systems.tsv", "filtered_systems_PPIKB.tsv", "filtered_systems_pepbi.tsv")]
NEAR = 3.0  # A, OpenMM createDisulfideBonds cutoff


def read_tsv(path):
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:]]


def as_list(d, key):
    v = d.get(key, [])
    return v if isinstance(v, list) else [v]


def atoms(d):
    cols = ["label_asym_id", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "label_comp_id",
            "label_atom_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z", "label_alt_id"]
    data = {c: as_list(d, f"_atom_site.{c}") for c in cols}
    n = len(data["Cartn_x"])
    out = []
    for i in range(n):
        out.append({c: (data[c][i] if data[c] else "?") for c in cols})
    for a in out:
        a["xyz"] = np.array([float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"])])
    return out


def disulf_rows(d, prefix="label"):
    """Return disulf rows as tuples ((chain, seq, ins), (chain, seq, ins), symm1, symm2)."""
    t = as_list(d, "_struct_conn.conn_type_id")
    rows = []
    for i, ct in enumerate(t):
        if ct != "disulf":
            continue
        def g(k):
            v = as_list(d, f"_struct_conn.{k}")
            return v[i] if v else "?"
        if prefix == "label":
            p1 = (g("ptnr1_label_asym_id"), g("ptnr1_label_seq_id"), "?")
            p2 = (g("ptnr2_label_asym_id"), g("ptnr2_label_seq_id"), "?")
            s1 = s2 = "1_555"
        else:
            p1 = (g("ptnr1_auth_asym_id"), g("ptnr1_auth_seq_id"), g("pdbx_ptnr1_PDB_ins_code"))
            p2 = (g("ptnr2_auth_asym_id"), g("ptnr2_auth_seq_id"), g("pdbx_ptnr2_PDB_ins_code"))
            s1, s2 = g("ptnr1_symmetry"), g("ptnr2_symmetry")
        rows.append((p1, p2, s1, s2))
    return rows


def fetch_deposited(pdb_id):
    DEPO.mkdir(exist_ok=True)
    dst = DEPO / f"{pdb_id}.cif.gz"
    if not dst.exists():
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id.upper()}.cif.gz", dst)
    with gzip.open(dst, "rt") as fh:
        tmp = DEPO / f"{pdb_id}.cif"
        tmp.write_text(fh.read())
    d = MMCIF2Dict(str(tmp))
    tmp.unlink()
    return d


def norm_ins(x):
    return "" if x in ("?", ".") else x


def main():
    assembly = {}
    for f in FILTERED:
        for r in read_tsv(f):
            if r["accepted"] == "Y":
                assembly[r["pdb_id"]] = r["assembly_num"]

    rows_out = []
    for e in read_tsv(SUMMARY):
        if "C" not in e["peptide_seq"]:
            continue
        pid = e["pdb_id"]
        pep = e["peptide"].split(":")[0]
        fx = MMCIF2Dict(str(FIXED / f"{pid}.cif"))
        fat = atoms(fx)
        sg = [a for a in fat if a["label_comp_id"] == "CYS" and a["label_atom_id"] == "SG"]
        sg_key = {(a["label_asym_id"], a["label_seq_id"]): a for a in sg}
        pep_sg = [a for a in sg if a["label_asym_id"] == pep]

        # 1-2. explicit disulfides in the exported structure
        intra, inter = [], []
        for p1, p2, _, _ in disulf_rows(fx, "label"):
            k1, k2 = p1[:2], p2[:2]
            if pep not in (k1[0], k2[0]):
                continue
            a1, a2 = sg_key[k1], sg_key[k2]
            dist = float(np.linalg.norm(a1["xyz"] - a2["xyz"]))
            (intra if k1[0] == k2[0] == pep else inter).append((a1, a2, dist))
        bonded = {(id(a), id(b)) for a, b, _ in intra + inter} | {(id(b), id(a)) for a, b, _ in intra + inter}

        # unbonded close SG pairs involving the peptide
        near_unbonded = []
        for a, b in combinations(sg, 2):
            if pep not in (a["label_asym_id"], b["label_asym_id"]) or (id(a), id(b)) in bonded:
                continue
            dd = float(np.linalg.norm(a["xyz"] - b["xyz"]))
            if dd < NEAR:
                near_unbonded.append(f"{a['label_asym_id']}{a['label_seq_id']}-{b['label_asym_id']}{b['label_seq_id']}:{dd:.2f}")

        # 3. map exported SG atoms -> deposited residue via the assembly input file
        asm = atoms(MMCIF2Dict(str(CACHE / f"{pid}-{assembly[pid]}.cif")))
        asm_sg = [a for a in asm if a["label_atom_id"] == "SG" and a["label_comp_id"] in ("CYS", "CYX")]
        def to_depo(a):
            for b in asm_sg:
                if np.allclose(a["xyz"], b["xyz"], atol=2e-3):
                    chain = re.sub(r"-\d+$", "", b["auth_asym_id"])
                    copy = b["auth_asym_id"] != chain
                    return (chain, b["auth_seq_id"], norm_ins(b["pdbx_PDB_ins_code"])), copy
            return None, False
        modeled, depo_of, sym_copy = [], {}, False
        for a in sg:
            if a["label_asym_id"] != pep and not any(a is x or a is y for x, y, _ in inter):
                continue
            key, copy = to_depo(a)
            sym_copy |= copy
            if key is None:
                if a["label_asym_id"] == pep:
                    modeled.append(f"{pep}{a['label_seq_id']}")
            else:
                depo_of[id(a)] = key

        def pair_key(a, b):
            ka, kb = depo_of.get(id(a)), depo_of.get(id(b))
            return frozenset([ka, kb]) if ka and kb else None
        exported_pairs = {pair_key(a, b) for a, b, _ in intra + inter}
        exported_pairs.discard(None)

        dep = fetch_deposited(pid)
        pep_depo_keys = {depo_of[id(a)] for a in pep_sg if id(a) in depo_of}
        dep_pairs, dep_intra, dep_inter, dep_sym, sym_detail = set(), 0, 0, 0, []
        for p1, p2, s1, s2 in disulf_rows(dep, "auth"):
            k1 = (p1[0], p1[1], norm_ins(p1[2]))
            k2 = (p2[0], p2[1], norm_ins(p2[2]))
            if k1 not in pep_depo_keys and k2 not in pep_depo_keys:
                continue
            if s1 != s2:  # crystal-symmetry mate: not part of the exported complex
                dep_sym += 1
                sym_detail.append(f"{k1[0]}{k1[1]}({s1})-{k2[0]}{k2[1]}({s2})")
                continue
            dep_pairs.add(frozenset([k1, k2]))
            if k1 in pep_depo_keys and k2 in pep_depo_keys:
                dep_intra += 1
            else:
                dep_inter += 1

        fmt = lambda L: ";".join(f"{a['label_asym_id']}{a['label_seq_id']}-{b['label_asym_id']}{b['label_seq_id']}:{d:.2f}" for a, b, d in L) or "-"
        rows_out.append(dict(
            pdb_id=pid, peptide_chain=pep, peptide_seq=e["peptide_seq"],
            n_pep_cys=sum(1 for c in e["peptide_seq"] if c == "C"),
            topology_label=e["peptide_topology"],
            exported_intra=len(intra), exported_pep_rec=len(inter),
            exported_bonds=fmt(intra + inter),
            deposited_intra=dep_intra, deposited_pep_rec=dep_inter, deposited_symmetry_bonds=dep_sym,
            agree="yes" if exported_pairs == dep_pairs else "NO",
            deposited_symmetry_detail=";".join(sym_detail) or "-",
            only_exported=len(exported_pairs - dep_pairs), only_deposited=len(dep_pairs - exported_pairs),
            modeled_sg=";".join(modeled) or "-", unbonded_sg_pairs_lt3A=";".join(near_unbonded) or "-",
            assembly_symmetry_copy="yes" if sym_copy else "no",
        ))
        print(pid, rows_out[-1]["exported_intra"], rows_out[-1]["exported_pep_rec"], rows_out[-1]["agree"])

    keys = list(rows_out[0])
    (HERE / "disulfide_audit.tsv").write_text(
        "\t".join(keys) + "\n" + "\n".join("\t".join(str(r[k]) for k in keys) for r in rows_out) + "\n")

    cyc = [r for r in rows_out if r["topology_label"] == "cyclic_disulfide"]
    all_d = [float(b.split(":")[1]) for r in rows_out for b in r["exported_bonds"].split(";") if ":" in b]
    lines = [
        f"Curated entries with >=1 peptide Cys: {len(rows_out)}",
        f"Labeled cyclic_disulfide: {len(cyc)}",
        f"  with exactly 1 / 2 / 3+ intra-peptide disulfides: "
        f"{sum(r['exported_intra']==1 for r in cyc)} / {sum(r['exported_intra']==2 for r in cyc)} / {sum(r['exported_intra']>=3 for r in cyc)}",
        f"Label consistent with exported topology (cyclic <=> >=1 intra bond): "
        f"{all((r['topology_label']=='cyclic_disulfide') == (r['exported_intra']>0) for r in rows_out)}",
        f"Entries with peptide-receptor disulfides in exported structure: {sum(r['exported_pep_rec']>0 for r in rows_out)}",
        f"Exported peptide disulfides: {len(all_d)}; SG-SG range {min(all_d):.3f}-{max(all_d):.3f} A" if all_d else "No exported peptide disulfides",
        f"Entries where exported pairs == deposited disulf records (same asymmetric-unit copy): {sum(r['agree']=='yes' for r in rows_out)}/{len(rows_out)}",
        f"Deposited disulfides to a crystal-symmetry mate (absent from exported complex by construction): "
        f"{sum(r['deposited_symmetry_bonds'] for r in rows_out)} in {sum(r['deposited_symmetry_bonds']>0 for r in rows_out)} entries: "
        + ", ".join(f"{r['pdb_id']} [{r['deposited_symmetry_detail']}]" for r in rows_out if r['deposited_symmetry_bonds']),
        f"Entries with SG modeled by PDBFixer: {sum(r['modeled_sg']!='-' for r in rows_out)} "
        f"(cyclic among them: {sum(r['modeled_sg']!='-' and r['topology_label']=='cyclic_disulfide' for r in rows_out)}): "
        + ", ".join(f"{r['pdb_id']} [{r['modeled_sg']}]" for r in rows_out if r['modeled_sg'] != '-'),
        f"Entries with unbonded SG-SG < {NEAR} A involving the peptide: {sum(r['unbonded_sg_pairs_lt3A']!='-' for r in rows_out)}",
        "", "Disagreements:",
    ] + [f"  {r['pdb_id']}: exported={r['exported_bonds']} deposited intra/pep-rec/symm="
         f"{r['deposited_intra']}/{r['deposited_pep_rec']}/{r['deposited_symmetry_bonds']} modeled={r['modeled_sg']}"
         for r in rows_out if r["agree"] != "yes"]
    (HERE / "disulfide_audit.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
