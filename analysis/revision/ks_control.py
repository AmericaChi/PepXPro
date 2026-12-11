"""Same Kennard-Stone 4D selection as v1 (dims dg, pep_len, rec_len, n_contacts; n=70), applied to pools
WITHOUT redundancy filtering, to separate the effect of redundancy filtering from the effect of the sampler.
Imports genSample functions read-only. Appends results to review_checks.txt."""
import csv, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]; sys.path.insert(0, str(ROOT))
from genSample.modules.sampling import kennard_stone_sample
from genSample.modules.utils import enrich_rows
V1 = ROOT / "pepxpro_benchmark/v1"; DIMS = ["dg", "pep_len", "rec_len", "n_contacts"]
d = pd.read_csv(HERE / "prodigy_900.tsv", sep="\t").set_index("pdb_id")
def rows_of(f): return enrich_rows(list(csv.DictReader(open(f), delimiter="\t")))
v1 = [r["pdb_id"] for r in csv.DictReader(open(V1 / "sample.tsv"), delimiter="\t")]
out = ["", "== J. Kennard-Stone 4D (same as v1) applied to pools without redundancy filtering =="]
rec155 = rows_of(V1 / "pool_redundancy.tsv"); ks155 = [r["pdb_id"] for r in kennard_stone_sample(rec155, 70, dims=DIMS)]
out.append(f"  reproduction: KS-70 on GC2 pool == v1: {sorted(ks155) == sorted(v1)} (shared {len(set(ks155) & set(v1))}/70)")
rng = np.random.default_rng(3)
for lab, f in (("eligible 696 (no redundancy filtering)", V1 / "pool_quality.tsv"),):
    rows = rows_of(f); ks = [r["pdb_id"] for r in kennard_stone_sample(rows, 70, dims=DIMS)]
    x, y = d.loc[ks, "dG_exp"], d.loc[ks, "dG_prodigy"]
    out.append(f"  KS-70 from {lab}: Pearson {pearsonr(x,y)[0]:.3f}, Spearman {spearmanr(x,y)[0]:.3f}, RMSE {np.sqrt(((y-x)**2).mean()):.2f}, dG SD {x.std(ddof=1):.2f}, shared with v1 {len(set(ks)&set(v1))}")
    # robustness of a deterministic selection: KS on 80% subsamples of the pool
    rs = []
    for _ in range(200):
        sub = [rows[i] for i in rng.choice(len(rows), int(0.8 * len(rows)), replace=False)]
        k2 = [r["pdb_id"] for r in kennard_stone_sample(sub, 70, dims=DIMS)]; rs.append(pearsonr(d.loc[k2, "dG_exp"], d.loc[k2, "dG_prodigy"])[0])
    out.append(f"    KS-70 on 200 random 80% subsamples of that pool: Pearson mean {np.mean(rs):.3f} [{np.percentile(rs,2.5):.3f}, {np.percentile(rs,97.5):.3f}]")
rs = []
for _ in range(200):
    sub = [rec155[i] for i in rng.choice(len(rec155), int(0.8 * len(rec155)), replace=False)]
    k2 = [r["pdb_id"] for r in kennard_stone_sample(sub, 70, dims=DIMS)]; rs.append(pearsonr(d.loc[k2, "dG_exp"], d.loc[k2, "dG_prodigy"])[0])
out.append(f"  KS-70 on 200 random 80% subsamples of GC2 pool: Pearson mean {np.mean(rs):.3f} [{np.percentile(rs,2.5):.3f}, {np.percentile(rs,97.5):.3f}]")
print("\n".join(out)); open(HERE / "review_checks.txt", "a").write("\n".join(out) + "\n")
