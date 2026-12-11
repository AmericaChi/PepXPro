"""Standardized annotations for the 70 Benchmark v1 receptors (Reviewer 2, Major 7).

For each v1 complex, the receptor chain is matched (by sequence) to its PDB polymer entity, and the
RCSB Data API (which integrates SIFTS) gives the UniProt accession, Pfam and InterPro domains and the
entity EC number. UniProt (rest.uniprot.org) gives the protein name, EC numbers and keywords.
A functional class is then assigned from these standardized annotations with explicit rules, in
this order (first match wins):
  immune          UniProt keyword Immunity / Adaptive immunity / Innate immunity, or MHC keyword
  enzyme          an EC number (UniProt or PDB entity)
  chaperone       UniProt keyword Chaperone
  transport       UniProt keyword Transport / Ion transport / Protein transport
  peptide-binding a Pfam peptide-recognition module (list PEPTIDE_DOMAINS below)
  regulatory      UniProt keyword Transcription regulation / Repressor / Activator
  structural      UniProt keyword Cytoskeleton / Actin-binding / Structural protein
  signal          UniProt keyword Signal transduction inhibitor / Receptor / Hormone / Growth factor
  other           none of the above
The keyword-based class currently used by Scrape (receptor_func_class) is reported alongside.

Usage:  conda activate pepxpro && python receptor_annotations.py
Outputs: receptor_annotations.tsv (one row per v1 receptor), receptor_annotations.txt (summary)
"""
import csv
import json
import time
import urllib.request
from collections import Counter
from difflib import SequenceMatcher
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]

PEPTIDE_DOMAINS = {  # Pfam peptide-recognition modules
    "PF00017": "SH2", "PF00018": "SH3", "PF07653": "SH3", "PF14604": "SH3", "PF00595": "PDZ",
    "PF13180": "PDZ", "PF17820": "PDZ", "PF00397": "WW", "PF00640": "PTB/PID", "PF08416": "PTB",
    "PF00244": "14-3-3", "PF00533": "BRCT", "PF00498": "FHA", "PF02213": "GYF", "PF00568": "EVH1/WH1",
    "PF00439": "Bromodomain", "PF00385": "Chromo", "PF00628": "PHD", "PF00567": "Tudor",
    "PF02820": "MBT", "PF00400": "WD40", "PF00515": "TPR", "PF13414": "TPR", "PF13181": "TPR",
    "PF00023": "Ankyrin", "PF12796": "Ankyrin", "PF00514": "Armadillo", "PF02138": "Beach/WD",
    "PF00036": "EF-hand", "PF13499": "EF-hand", "PF13833": "EF-hand", "PF00168": "C2",
    "PF00169": "PH", "PF00788": "RA", "PF02196": "RBD", "PF00071": "Ras", "PF01476": "LysM",
    "PF00412": "LIM", "PF00307": "CH", "PF08238": "Sel1", "PF00226": "DnaJ",
    "PF02174": "PTB (IRS-type)", "PF00658": "PABC/MLLE", "PF00790": "VHS", "PF12763": "EH",
}
KW = {
    "immune": {"Immunity", "Adaptive immunity", "Innate immunity", "MHC I", "MHC II", "Immunoglobulin"},
    "chaperone": {"Chaperone"},
    "transport": {"Transport", "Ion transport", "Protein transport", "Sugar transport", "Lipid transport"},
    "regulatory": {"Transcription regulation", "Repressor", "Activator", "Transcription", "Apoptosis"},
    "structural": {"Cytoskeleton", "Actin-binding", "Structural protein", "Microtubule", "Capsid protein"},
    "signal": {"Receptor", "Hormone", "Growth factor", "Cytokine", "Signal transduction inhibitor",
               "Chemotaxis", "Two-component regulatory system"},
}

QUERY = """{entries(entry_ids:[%s]){rcsb_id polymer_entities{rcsb_id
 entity_poly{pdbx_seq_one_letter_code_can}
 rcsb_polymer_entity{pdbx_description pdbx_ec}
 rcsb_polymer_entity_container_identifiers{uniprot_ids}
 rcsb_polymer_entity_annotation{type annotation_id name}}}}"""


def post(query):
    req = urllib.request.Request("https://data.rcsb.org/graphql", data=json.dumps({"query": query}).encode(),
                                 headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=60))["data"]["entries"]


def uniprot(acc):
    url = (f"https://rest.uniprot.org/uniprotkb/{acc}.json?fields=protein_name,ec,keyword,gene_names")
    try:
        d = json.load(urllib.request.urlopen(url, timeout=60))
    except Exception:
        return {}
    pd = d.get("proteinDescription", {})
    rec = pd.get("recommendedName") or (pd.get("submissionNames") or [{}])[0]
    name = rec.get("fullName", {}).get("value", "")
    ecs = [e["value"] for e in rec.get("ecNumbers", [])]
    kws = {k["name"] for k in d.get("keywords", [])}
    gene = (d.get("genes") or [{}])[0].get("geneName", {}).get("value", "")
    return dict(name=name, ec=ecs, keywords=kws, gene=gene)


def classify(ent_ec, up, pfam):
    kws = up.get("keywords", set())
    if kws & KW["immune"]:
        return "immune"
    if ent_ec or up.get("ec"):
        return "enzyme"
    for cls in ("chaperone", "transport"):
        if kws & KW[cls]:
            return cls
    if any(p in PEPTIDE_DOMAINS for p, _ in pfam):
        return "peptide-binding"
    for cls in ("regulatory", "structural", "signal"):
        if kws & KW[cls]:
            return cls
    return "other"


def main():
    merged = {r["pdb_id"]: r for r in csv.DictReader(open(ROOT / "scrape/outputs/summary_merged.tsv"), delimiter="\t")}
    ids = [r["pdb_id"] for r in csv.DictReader(open(ROOT / "pepxpro_benchmark/v1/sample.tsv"), delimiter="\t")]
    entries = {}
    for k in range(0, len(ids), 35):
        chunk = ids[k:k + 35]
        for e in post(QUERY % ",".join(f'"{p.upper()}"' for p in chunk)):
            entries[e["rcsb_id"].lower()] = e
    rows = []
    for pid in ids:
        m = merged[pid]
        rseq = m["receptor_seq"].split(":", 1)[1].split("|")[0]
        best, score = None, -1
        for ent in entries[pid]["polymer_entities"]:
            s = ent["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "")
            sc = SequenceMatcher(None, rseq, s).ratio()
            if sc > score:
                best, score = ent, sc
        ann = best["rcsb_polymer_entity_annotation"] or []
        pfam = sorted({(a["annotation_id"], a["name"]) for a in ann if a["type"] == "Pfam"})
        ipr = sorted({(a["annotation_id"], a["name"]) for a in ann if a["type"] == "InterPro"})
        accs = best["rcsb_polymer_entity_container_identifiers"]["uniprot_ids"] or []
        up = uniprot(accs[0]) if accs else {}
        time.sleep(0.1)
        ent_ec = best["rcsb_polymer_entity"]["pdbx_ec"]
        new = classify(ent_ec, up, pfam)
        rows.append(dict(
            pdb_id=pid.upper(), keyword_class=m["receptor_func_class"], standardized_class=new,
            uniprot=";".join(accs) or "-", uniprot_name=up.get("name", "") or best["rcsb_polymer_entity"]["pdbx_description"],
            gene=up.get("gene", ""), ec=";".join(sorted(set(up.get("ec", [])) | ({ent_ec} if ent_ec else set()))) or "-",
            pfam="; ".join(f"{a} {n.split(' (')[0]}" for a, n in pfam) or "-",
            interpro="; ".join(a for a, _ in ipr) or "-",
            entity_match=round(score, 2),
            uniprot_keywords="; ".join(sorted(up.get("keywords", set()))),
        ))
    with open(HERE / "receptor_annotations.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    old, new = Counter(r["keyword_class"] for r in rows), Counter(r["standardized_class"] for r in rows)
    trans = Counter((r["keyword_class"], r["standardized_class"]) for r in rows)
    lines = [f"Benchmark v1 receptors: {len(rows)}",
             f"With UniProt accession: {sum(r['uniprot'] != '-' for r in rows)}; with Pfam domain: {sum(r['pfam'] != '-' for r in rows)}; "
             f"with EC number: {sum(r['ec'] != '-' for r in rows)}",
             f"Entity match by sequence (SequenceMatcher ratio) min: {min(r['entity_match'] for r in rows)}",
             "", f"{'class':16s}{'keyword':>9s}{'standardized':>14s}"]
    for c in sorted(set(old) | set(new), key=lambda c: -new.get(c, 0)):
        lines.append(f"{c:16s}{old.get(c, 0):9d}{new.get(c, 0):14d}")
    lines += ["", "Keyword 'other' -> standardized:"] + [
        f"  {n:3d}  {b}" for (a, b), n in sorted(trans.items(), key=lambda x: -x[1]) if a == "other"]
    lines += ["", "Changed classes (keyword -> standardized):"] + [
        f"  {r['pdb_id']}: {r['keyword_class']} -> {r['standardized_class']} | {r['uniprot_name']} | Pfam: {r['pfam']} | EC {r['ec']}"
        for r in rows if r["keyword_class"] != r["standardized_class"]]
    (HERE / "receptor_annotations.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
