"""Check that every curated structure can actually be parameterized with AMBER14 in OpenMM.

The Scrape AMBER14 check (filter.py::check_amber14) is a residue-name whitelist. This script
tests real parameterization: each fixed CIF is protonated at pH 7.0 (PDBFixer) and an OpenMM
System is built with amber14-all.xml + amber14/tip3p.xml (ions). Nothing is written to disk
except the report.

Usage:  conda activate pepxpro && python amber14_param_check.py
Output: amber14_param_check.txt (summary) and amber14_param_check_failures.tsv
"""
from pathlib import Path

from openmm.app import ForceField, NoCutoff
from pdbfixer import PDBFixer

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SUMMARY = ROOT / "scrape" / "outputs" / "summary_merged.tsv"
FIXED = ROOT / "scrape" / "fixed_cif"


def main():
    ids = [l.split("\t")[0] for l in SUMMARY.read_text().splitlines()[1:]]
    ff = ForceField("amber14-all.xml", "amber14/tip3p.xml")
    ok, failures = 0, []
    for i, pid in enumerate(ids, 1):
        try:
            fx = PDBFixer(filename=str(FIXED / f"{pid}.cif"))
            fx.addMissingHydrogens(7.0)
            ff.createSystem(fx.topology, nonbondedMethod=NoCutoff)
            ok += 1
        except Exception as exc:
            failures.append((pid, type(exc).__name__, str(exc).splitlines()[0][:200]))
        if i % 100 == 0:
            print(f"  {i}/{len(ids)}")
    (HERE / "amber14_param_check_failures.tsv").write_text(
        "pdb_id\terror\tmessage\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in failures))
    summary = (f"Merged curated pool: {len(ids)} structures\n"
               f"Parameterized with AMBER14 (amber14-all + tip3p ions) after protonation at pH 7.0: "
               f"{ok}/{len(ids)}\nFailures: {len(failures)} (see amber14_param_check_failures.tsv)\n")
    (HERE / "amber14_param_check.txt").write_text(summary)
    print(summary)


if __name__ == "__main__":
    main()
