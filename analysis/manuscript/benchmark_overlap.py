"""PDB ID overlap between PepXPro and published protein-peptide benchmarks (Reviewer 1, Major 4) -> S5 Table.

Benchmark PDB ID lists are in ExternalMaterial/:
  LEADS-PEP_PDBIDs.csv (Hauser & Windshugel 2016), PepPro_PDBIDs.csv (Xu et al. 2020),
  PepPCBench_core_PDBIDs.csv / PepPCBench_full_PDBIDs.csv (Zhai et al. 2025; core_set from
  clusters/clusters_query.json and job list from results/job_summary.csv of
  github.com/zhaisilong/PepPCBench).
Wang et al. 2024: Wang2024_PpISABM_benchmark_PDBIDs.csv (102, supplementary Table S2) and
Wang2024_PpISADS_full_PDBIDs.csv (356, Table S1), extracted from ExternalMaterial/wangetal/SM_TableS*.xls.

Usage:  python benchmark_overlap.py   ->  benchmark_overlap.txt
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EXT = HERE / "ExternalMaterial"


def ids(path, col="pdb_id"):
    with open(path, encoding="utf-8-sig") as fh:
        return {r[col].strip().upper() for r in csv.DictReader(fh, delimiter="\t" if path.suffix == ".tsv" else ",")}


v1 = ids(ROOT / "pepxpro_benchmark" / "v1" / "sample.tsv")
pool = ids(ROOT / "scrape" / "outputs" / "summary_merged.tsv")
lines = [f"PepXPro Benchmark v1: {len(v1)} PDB IDs; merged curated pool: {len(pool)} PDB IDs", ""]
for name, f in [("LEADS-PEP", "LEADS-PEP_PDBIDs.csv"), ("PepPro", "PepPro_PDBIDs.csv"),
                ("PepPCBench core", "PepPCBench_core_PDBIDs.csv"), ("PepPCBench full", "PepPCBench_full_PDBIDs.csv")]:
    s = ids(EXT / f)
    lines.append(f"{name}: {len(s)} unique PDB IDs | in v1: {len(s & v1)} {sorted(s & v1)} | "
                 f"in curated pool: {len(s & pool)} {sorted(s & pool)}")
for name, f in [("Wang et al. 2024 PpI[S/A]BM benchmark", "Wang2024_PpISABM_benchmark_PDBIDs.csv"),
                ("Wang et al. 2024 PpI[S/A]DS full set", "Wang2024_PpISADS_full_PDBIDs.csv")]:
    s_ = ids(EXT / f)
    lines.append(f"{name}: {len(s_)} unique PDB IDs | in v1: {len(s_ & v1)} {sorted(s_ & v1)} | "
                 f"in curated pool: {len(s_ & pool)} {sorted(s_ & pool)}")
(HERE / "benchmark_overlap.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
