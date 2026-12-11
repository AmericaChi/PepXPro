"""Supplementary figure + numbers for the PRODIGY analysis (Reviewer 2, Major 8). Uses prodigy_900.tsv and the
stored random-subset draws (compare_sets.py); no PRODIGY re-run. Outputs: S_PRODIGY_Fig.pdf/.png, supp_numbers.txt
Interval types: bootstrap 95% CI (resampling complexes of ONE set; uncertainty of that set's estimate) vs
empirical 2.5-97.5 percentile ranges (spread of the metric across different subsets drawn from a pool)."""
import csv, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]; sys.path.insert(0, str(ROOT))
from genSample.modules.sampling import kennard_stone_sample
from genSample.modules.utils import enrich_rows
V1 = ROOT / "pepxpro_benchmark/v1"; DIMS = ["dg", "pep_len", "rec_len", "n_contacts"]; N = 70
BLUE, ORANGE, GRAY, INK = "#257de0", "#f47230", "#8a8a8a", "#222222"
d = pd.read_csv(HERE / "prodigy_900.tsv", sep="\t").set_index("pdb_id")
rows_of = lambda f: enrich_rows(list(csv.DictReader(open(f), delimiter="\t")))
ids = lambda f: [r["pdb_id"] for r in csv.DictReader(open(f), delimiter="\t")]
P900, P696, P155, v1 = d.index.tolist(), ids(V1 / "pool_quality.tsv"), ids(V1 / "pool_redundancy.tsv"), ids(V1 / "sample.tsv")
pr = lambda s: pearsonr(d.loc[s, "dG_exp"], d.loc[s, "dG_prodigy"])[0]
sp = lambda s: spearmanr(d.loc[s, "dG_exp"], d.loc[s, "dG_prodigy"])[0]
rmse = lambda s: float(np.sqrt(np.mean((d.loc[s, "dG_prodigy"] - d.loc[s, "dG_exp"]) ** 2)))
def boot(s, f, B=5000, seed=1):
    g = np.random.default_rng(seed); s = np.array(s); v = [f(list(g.choice(s, len(s), replace=True))) for _ in range(B)]
    return np.percentile(v, [2.5, 97.5])
L = []
# A. construction stages
stages = [("Curated\npool", P900), ("Single-chain\nreceptors", P696), ("Non-redundant\n(GC2)", P155), ("Benchmark\nv1", v1)]
A = []
L.append("A. Dataset construction stages (whole set; bootstrap 95% CI, 5000 resamples)")
for name, s in stages:
    a = dict(name=name, n=len(s), r=pr(s), rci=boot(s, pr), rho=sp(s), rhoci=boot(s, sp, seed=2), rmse=rmse(s), rmseci=boot(s, rmse, seed=3),
             sd=d.loc[s, "dG_exp"].std(ddof=1)); A.append(a)
    L.append(f"  {name.replace(chr(10),' '):26s} n={len(s):3d}  r {a['r']:.2f} [{a['rci'][0]:.2f}, {a['rci'][1]:.2f}]  rho {a['rho']:.2f} [{a['rhoci'][0]:.2f}, {a['rhoci'][1]:.2f}]  "
             f"RMSE {a['rmse']:.2f} [{a['rmseci'][0]:.2f}, {a['rmseci'][1]:.2f}]  SD dG {a['sd']:.2f}")
mc = [p for p in P900 if p not in set(P696)]
L.append(f"  excluded multi-chain receptors n={len(mc)}: r {pr(mc):.2f} [{boot(mc, pr)[0]:.2f}, {boot(mc, pr)[1]:.2f}], mean signed error {(d.loc[mc].dG_prodigy-d.loc[mc].dG_exp).mean():.2f} kcal/mol "
         f"(single-chain {(d.loc[P696].dG_prodigy-d.loc[P696].dG_exp).mean():.2f})")
# B. controlled KS comparison
r696, r155 = rows_of(V1 / "pool_quality.tsv"), rows_of(V1 / "pool_redundancy.tsv")
ks696 = [r["pdb_id"] for r in kennard_stone_sample(r696, N, dims=DIMS)]; ks155 = [r["pdb_id"] for r in kennard_stone_sample(r155, N, dims=DIMS)]
assert sorted(ks155) == sorted(v1)
g = np.random.default_rng(3)
def sub_ks(rows):
    out = []
    for _ in range(200):
        sub = [rows[i] for i in g.choice(len(rows), int(0.8 * len(rows)), replace=False)]
        out.append(pr([r["pdb_id"] for r in kennard_stone_sample(sub, N, dims=DIMS)]))
    return np.array(out)
s696, s155 = sub_ks(r696), sub_ks(r155)
B = [("Without redundancy\nfiltering", ks696, s696), ("With redundancy\nfiltering (= v1)", ks155, s155)]
L.append("\nB. Same Kennard-Stone 4D selection (n=70), pool with vs without redundancy filtering")
for name, ks, ss in B:
    ci = boot(ks, pr)
    L.append(f"  {name.replace(chr(10),' '):36s} r {pr(ks):.2f} [bootstrap {ci[0]:.2f}, {ci[1]:.2f}]  rho {sp(ks):.2f}  RMSE {rmse(ks):.2f}  SD dG {d.loc[ks,'dG_exp'].std(ddof=1):.2f} | "
             f"80% pool subsamples: r mean {ss.mean():.2f}, empirical range [{np.percentile(ss,2.5):.2f}, {np.percentile(ss,97.5):.2f}]")
L.append(f"  complexes shared by the two selections: {len(set(ks696) & set(ks155))}")
# C. random subsets (stored draws)
un = pd.read_csv(HERE / "compare_sets_draws.tsv", sep="\t"); ma = pd.read_csv(HERE / "compare_sets_draws_dGmatched.tsv", sep="\t")
pools = [("Curated pool (900)", "Curated"), ("Eligible pool (696)", "Single-chain"), ("Non-redundant pool (155)", "Non-redundant")]
L.append("\nC. Random 70-complex subsets (1000 per pool; mean and empirical 2.5-97.5 percentile range)")
for key, lab in pools:
    for tag, D_ in (("unmatched", un), ("dG-matched", ma)):
        x = D_[D_.pool == key].pearson
        L.append(f"  {lab:14s} {tag:10s} r {x.mean():.2f} [{np.percentile(x,2.5):.2f}, {np.percentile(x,97.5):.2f}]  mean SD dG {D_[D_.pool==key].sd_dG_exp.mean():.2f}")
L.append("  note: subsets of the 155 pool share on average ~32-35 of 70 complexes with v1 (not independent of v1)")
# D. pool-size control
g2 = np.random.default_rng(7); null = np.array([pr(list(g2.choice(P696, len(P155), replace=False))) for _ in range(2000)])
L.append(f"\nD. Pool-size control: random 155-complex subsets of the single-chain pool: r mean {null.mean():.2f} [{np.percentile(null,2.5):.2f}, {np.percentile(null,97.5):.2f}]; "
         f"GC2 r {pr(P155):.2f} (percentile {100*np.mean(null < pr(P155)):.1f})")
(HERE / "supp_numbers.txt").write_text("\n".join(L) + "\n"); print("\n".join(L))

# ---------------- figure ----------------
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#555555",
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "font.family": "DejaVu Sans"})
YL = (-0.15, 0.85)
NAMES = {"900": "Curated\npool", "696": "Eligible\npool", "155": "Non-redundant\npool (GC2)", "v1": "Benchmark\nv1"}
fig, ax = plt.subplots(2, 2, figsize=(7.5, 5.6))
def lab(a, t): a.text(-0.16, 1.06, t, transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom")
def zero(a): pass  # zero line removed (author request)
# A
a = ax[0, 0]; x = np.arange(len(A)); keys = ["900", "696", "155", "v1"]
for off, key, ci, col, mk, nm in ((-0.12, "r", "rci", BLUE, "o", "Pearson r"), (0.12, "rho", "rhoci", ORANGE, "s", "Spearman ρ")):
    y = [s_[key] for s_ in A]; e = np.array([[s_[key] - s_[ci][0], s_[ci][1] - s_[key]] for s_ in A]).T
    a.errorbar(x + off, y, yerr=e, fmt=mk, color=col, mfc=col if mk == "o" else "white", mew=1.5, ms=6, lw=1.5, label=nm)
a.set_xticks(x); a.set_xticklabels([f"{NAMES[k]}\n(n = {s_['n']})" for k, s_ in zip(keys, A)], fontsize=7)
zero(a); a.set_ylabel("Correlation with experimental ΔG"); a.set_ylim(*YL)
a.legend(frameon=False, loc="upper left", fontsize=7); a.set_title("Construction stages", fontsize=8.5, loc="left"); lab(a, "A")
# B
a = ax[0, 1]
for i, (name, ks, ss) in enumerate(B):
    jit = np.random.default_rng(i).uniform(-0.12, 0.12, len(ss))
    a.scatter(np.full(len(ss), i) + jit, ss, s=6, color=GRAY, alpha=0.35, lw=0, zorder=1, label="KS on 80% pool subsamples" if i == 0 else None)
    ci = boot(ks, pr); r0 = pr(ks)
    a.errorbar(i + 0.25, r0, yerr=[[r0 - ci[0]], [ci[1] - r0]], fmt="o", color=BLUE, ms=7, lw=1.8, zorder=3, label="KS on full pool" if i == 0 else None)
a.set_xticks([0.12, 1.12]); a.set_xticklabels(["Eligible pool\n(n = 696)", "Non-redundant pool\n(GC2, n = 155)"], fontsize=7)
a.annotate("Benchmark v1", xy=(1.25, pr(v1)), xytext=(1.33, pr(v1)), fontsize=7, color=INK, va="center")
a.set_xlim(-0.5, 1.75); zero(a); a.set_ylabel("Pearson r"); a.set_ylim(*YL)
a.legend(frameon=False, loc="upper left", fontsize=7); a.set_title("Same Kennard–Stone selection (n = 70)", fontsize=8.5, loc="left"); lab(a, "B")
# C
a = ax[1, 0]; x = np.arange(len(pools))
for off, D_, col, mk, nm in ((-0.12, un, BLUE, "o", "Uniform sampling"), (0.12, ma, ORANGE, "s", "ΔG-weighted sampling")):
    m_ = [D_[D_.pool == k].pearson.mean() for k, _ in pools]
    lo = [np.percentile(D_[D_.pool == k].pearson, 2.5) for k, _ in pools]; hi = [np.percentile(D_[D_.pool == k].pearson, 97.5) for k, _ in pools]
    a.errorbar(x + off, m_, yerr=[np.subtract(m_, lo), np.subtract(hi, m_)], fmt=mk, color=col, mfc=col if mk == "o" else "white", mew=1.5, ms=6, lw=1.5, label=nm)
v1r, v1ci = pr(v1), boot(v1, pr)
a.axhspan(v1ci[0], v1ci[1], color="#e3e3e3", zorder=0); a.axhline(v1r, color=INK, lw=1, ls="--", zorder=0.5)
a.set_xticks(x); a.set_xticklabels([NAMES[k] for k in ("900", "696", "155")], fontsize=7)
a.set_ylabel("Pearson r (n = 70 per subset)"); a.set_ylim(*YL)
from matplotlib.patches import Patch; from matplotlib.lines import Line2D
leg1 = a.legend(frameon=False, loc="upper left", fontsize=7); a.add_artist(leg1)
lg2 = a.legend(handles=[Line2D([], [], color=INK, ls="--", lw=1, label="Benchmark v1"),
                  Patch(color="#e3e3e3", label="Bootstrap 95% CI (v1)")], frameon=True, loc="lower right", fontsize=7)
lg2.get_frame().set_facecolor("white"); lg2.get_frame().set_edgecolor("white"); lg2.get_frame().set_alpha(1)
a.set_title("Random subsets", fontsize=8.5, loc="left"); lab(a, "C")
# D
a = ax[1, 1]
a.hist(null, bins=40, color=GRAY, alpha=0.7, edgecolor="white", linewidth=0.5)
pct = int(100 * np.mean(null < pr(P155)))
a.axvline(pr(P155), color=BLUE, lw=2); a.text(pr(P155) + 0.01, a.get_ylim()[1] * 0.92, f"GC2 (r = {pr(P155):.3f})\n{pct}th percentile", fontsize=7, color=INK, va="top")
a.set_xlabel("Pearson r (n = 155 per pool)"); a.set_ylabel("Frequency")
a.set_title("Pool-size control", fontsize=8.5, loc="left"); lab(a, "D")
fig.tight_layout(h_pad=2.2, w_pad=2.0)
fig.savefig(HERE / "S_PRODIGY_Fig.pdf"); fig.savefig(HERE / "S_PRODIGY_Fig.png", dpi=300)
