"""Compare PRODIGY performance on Benchmark v1 vs random 70-complex subsets drawn from
less curated pools (exploratory; Reviewer 2 Major 8). Input: prodigy_900.tsv (run_prodigy.py).
Pools: curated (900), eligible single-chain (696, v1/pool_quality.tsv),
non-redundant GC2 (155, v1/pool_redundancy.tsv); v1 = Kennard-Stone 4D selection (70).
Outputs: compare_sets.txt, compare_sets_draws.tsv, compare_sets.png"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]; V1 = ROOT / "pepxpro_benchmark/v1"
d = pd.read_csv(HERE / "prodigy_900.tsv", sep="\t").set_index("pdb_id")
ids = lambda f: pd.read_csv(f, sep="\t")["pdb_id"].tolist()
pools = {"Curated pool (900)": d.index.tolist(), "Eligible pool (696)": ids(V1 / "pool_quality.tsv"),
         "Non-redundant pool (155)": ids(V1 / "pool_redundancy.tsv")}
v1 = ids(V1 / "sample.tsv"); N, DRAWS = len(v1), 1000

def metrics(sub):
    x, y = d.loc[sub, "dG_exp"].values, d.loc[sub, "dG_prodigy"].values
    return dict(pearson=pearsonr(x, y)[0], spearman=spearmanr(x, y)[0],
                rmse=float(np.sqrt(np.mean((y - x) ** 2))), mae=float(np.mean(np.abs(y - x))),
                sd_dG_exp=float(np.std(x, ddof=1)))
rng = np.random.default_rng(42)
mv1 = metrics(v1); rows = []; lines = [f"PRODIGY vs experimental dG; subsets of N={N}; {DRAWS} random draws per pool (seed 42)", ""]
lines.append(f"{'set':28s}{'Pearson':>22s}{'Spearman':>22s}{'RMSE':>22s}{'MAE':>22s}{'SD dG_exp':>12s}")
fmt = lambda a: f"{np.mean(a):6.3f} [{np.percentile(a,2.5):6.3f},{np.percentile(a,97.5):6.3f}]"
for name, pool in pools.items():
    whole = metrics(pool)
    draws = pd.DataFrame([metrics(list(rng.choice(pool, N, replace=False))) for _ in range(DRAWS)]); draws["pool"] = name
    rows.append(draws)
    lines.append(f"{name+' whole':28s}" + "".join(f"{whole[k]:>22.3f}" for k in ["pearson", "spearman", "rmse", "mae"]) + f"{whole['sd_dG_exp']:>12.2f}")
    lines.append(f"{'  random 70 (mean [95%])':28s}" + "".join(f"{fmt(draws[k]):>22s}" for k in ["pearson", "spearman", "rmse", "mae"]) + f"{draws['sd_dG_exp'].mean():>12.2f}")
    lines.append("  v1 percentile within random draws: " + ", ".join(
        f"{k} {100*np.mean(draws[k] < mv1[k]):.1f}" for k in ["pearson", "spearman", "rmse", "mae"]))
lines.append(f"{'Benchmark v1 (70)':28s}" + "".join(f"{mv1[k]:>22.3f}" for k in ["pearson", "spearman", "rmse", "mae"]) + f"{mv1['sd_dG_exp']:>12.2f}")
allr = pd.concat(rows); allr.to_csv(HERE / "compare_sets_draws.tsv", sep="\t", index=False)
(HERE / "compare_sets.txt").write_text("\n".join(lines) + "\n"); print("\n".join(lines))
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
for a, k, lab in zip(ax, ["pearson", "spearman", "rmse"], ["Pearson r", "Spearman ρ", "RMSE (kcal/mol)"]):
    for name in pools:
        a.hist(allr.loc[allr.pool == name, k], bins=40, alpha=0.45, label=name)
    a.axvline(mv1[k], color="k", lw=2, label="Benchmark v1"); a.set_xlabel(lab); a.set_ylabel("Random subsets")
ax[0].legend(fontsize=7, frameon=False); fig.tight_layout(); fig.savefig(HERE / "compare_sets.png", dpi=200)

# ---- Control: random subsets matched to the dG distribution of v1 (removes the range effect) ----
bins = np.arange(np.floor(d.dG_exp.min()) - 1, np.ceil(d.dG_exp.max()) + 2, 1.0)
v1_hist = np.histogram(d.loc[v1, "dG_exp"], bins)[0] / N
lines2 = ["", "Control: random 70 subsets with dG distribution matched to v1 (1 kcal/mol bins, weighted sampling)"]
mrows = []
for name, pool in pools.items():
    x = d.loc[pool, "dG_exp"].values
    b = np.clip(np.digitize(x, bins) - 1, 0, len(v1_hist) - 1)
    pool_hist = np.bincount(b, minlength=len(v1_hist)) / len(pool)
    w = np.where(pool_hist[b] > 0, v1_hist[b] / np.where(pool_hist[b] > 0, pool_hist[b], 1), 0); w = w / w.sum()
    draws = pd.DataFrame([metrics(list(rng.choice(pool, N, replace=False, p=w))) for _ in range(DRAWS)]); draws["pool"] = name
    mrows.append(draws)
    lines2.append(f"{name:28s}" + "".join(f"{fmt(draws[k]):>22s}" for k in ["pearson", "spearman", "rmse", "mae"]) + f"{draws['sd_dG_exp'].mean():>12.2f}")
    lines2.append("  v1 percentile: " + ", ".join(f"{k} {100*np.mean(draws[k] < mv1[k]):.1f}" for k in ["pearson", "spearman", "rmse", "mae"]))
pd.concat(mrows).to_csv(HERE / "compare_sets_draws_dGmatched.tsv", sep="\t", index=False)
with open(HERE / "compare_sets.txt", "a") as fh: fh.write("\n".join(lines2) + "\n")
print("\n".join(lines2))
