"""Critical review of the PRODIGY exploratory analysis (no PRODIGY re-run). Writes review_checks.txt.
Sections: A matching diagnostics, B pool size / sampling fraction, C chains + residues dropped by PRODIGY,
D outliers / v1 uncertainty, E receptor families, F multi-chain, G training-set independence."""
import csv, json, re, subprocess, tempfile, urllib.request
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr, ks_2samp, wasserstein_distance
from Bio.PDB import MMCIFParser
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]; V1 = ROOT / "pepxpro_benchmark/v1"
TMP = Path(tempfile.mkdtemp())
OUT = []
def say(*a): s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)
d = pd.read_csv(HERE / "prodigy_900.tsv", sep="\t").set_index("pdb_id")
m = pd.read_csv(ROOT / "scrape/outputs/summary_merged.tsv", sep="\t", dtype=str).set_index("pdb_id")
ids = lambda f: pd.read_csv(f, sep="\t")["pdb_id"].tolist()
P900, P696, P155, v1 = d.index.tolist(), ids(V1 / "pool_quality.tsv"), ids(V1 / "pool_redundancy.tsv"), ids(V1 / "sample.tsv")
pools = {"900": P900, "696": P696, "155": P155}; N, DRAWS = 70, 1000
r_ = lambda s: pearsonr(d.loc[s, "dG_exp"], d.loc[s, "dG_prodigy"])[0]
rho_ = lambda s: spearmanr(d.loc[s, "dG_exp"], d.loc[s, "dG_prodigy"])[0]
rmse_ = lambda s: float(np.sqrt(np.mean((d.loc[s, "dG_prodigy"] - d.loc[s, "dG_exp"]) ** 2)))
say("subset relations: v1<=155:", set(v1) <= set(P155), " 155<=696:", set(P155) <= set(P696), " 696<=900:", set(P696) <= set(P900))

# ---------- A. reproduce the exact draws of compare_sets.py and diagnose the dG matching ----------
say("\n== A. dG matching (bins 1 kcal/mol; weighted sampling WITHOUT replacement, numpy Generator seed 42, sequential) ==")
rng = np.random.default_rng(42)
unm = {k: [list(rng.choice(p, N, replace=False)) for _ in range(DRAWS)] for k, p in pools.items()}
bins = np.arange(np.floor(d.dG_exp.min()) - 1, np.ceil(d.dG_exp.max()) + 2, 1.0)
v1x = d.loc[v1, "dG_exp"].values; v1_hist = np.histogram(v1x, bins)[0] / N
mat = {}
for k, pool in pools.items():
    x = d.loc[pool, "dG_exp"].values; b = np.clip(np.digitize(x, bins) - 1, 0, len(v1_hist) - 1)
    ph = np.bincount(b, minlength=len(v1_hist)) / len(pool)
    w = np.where(ph[b] > 0, v1_hist[b] / np.where(ph[b] > 0, ph[b], 1), 0); w = w / w.sum()
    mat[k] = [list(rng.choice(pool, N, replace=False, p=w)) for _ in range(DRAWS)]
check = pd.read_csv(HERE / "compare_sets_draws_dGmatched.tsv", sep="\t")
say("reproduction check (mean Pearson of matched draws, stored vs recomputed):",
    {k: (round(check[check.pool.str.contains(f'({k})', regex=False)].pearson.mean(), 4), round(np.mean([r_(s) for s in mat[k]]), 4)) for k in pools})
say(f"v1 dG: mean {v1x.mean():.2f}  SD {v1x.std(ddof=1):.2f}  range {v1x.min():.1f}..{v1x.max():.1f}")
for lab, D_ in (("unmatched", unm), ("matched", mat)):
    for k in pools:
        sds = [d.loc[s, 'dG_exp'].std(ddof=1) for s in D_[k]]; mus = [d.loc[s, 'dG_exp'].mean() for s in D_[k]]
        ks = [ks_2samp(d.loc[s, 'dG_exp'], v1x).statistic for s in D_[k]]
        wd = [wasserstein_distance(d.loc[s, 'dG_exp'], v1x) for s in D_[k]]
        ov = [len(set(s) & set(v1)) for s in D_[k]]
        say(f"  {lab:9s} pool {k}: dG mean {np.mean(mus):.2f} SD {np.mean(sds):.2f} | KS D vs v1 median {np.median(ks):.3f} "
            f"(p<0.05 in {np.mean([ks_2samp(d.loc[s,'dG_exp'], v1x).pvalue < .05 for s in D_[k]])*100:.0f}% of draws) | "
            f"W1 {np.median(wd):.2f} | overlap with v1: mean {np.mean(ov):.1f}/70 (max {max(ov)})")
# does matching on dG also shift other properties? (bias check)
for k in ("696", "155"):
    for feat in ("pep_len", "rec_len"):
        col = m.loc[:, "peptide" if feat == "pep_len" else "receptor"].str.split(":").str[1].astype(float)
        say(f"  {feat} mean: v1 {col[v1].mean():.1f} | unmatched {k} {np.mean([col[s].mean() for s in unm[k]]):.1f} | matched {k} {np.mean([col[s].mean() for s in mat[k]]):.1f}")
# r within matched draws excluding v1 members (155 pool overlap)
mat155_nov1 = [r_([p for p in s if p not in v1]) for s in mat["155"]]
say(f"  155 matched, Pearson computed after removing v1 members from each draw: mean {np.mean(mat155_nov1):.3f}")
rest155 = [p for p in P155 if p not in v1]
say(f"  the 85 non-redundant complexes NOT in v1: Pearson {r_(rest155):.3f}, Spearman {rho_(rest155):.3f}, RMSE {rmse_(rest155):.2f}, dG SD {d.loc[rest155,'dG_exp'].std(ddof=1):.2f}")

# ---------- B. pool size / sampling fraction ----------
say("\n== B. sampling fraction and size-matched null ==")
for k, p in pools.items():
    fpc = np.sqrt((len(p) - N) / (len(p) - 1)); sd = np.std([r_(s) for s in unm[k]])
    say(f"  pool {k}: n/N = {N/len(p):.2f}, finite-population factor {fpc:.2f}, SD of Pearson across draws {sd:.3f}, SD/FPC {sd/fpc:.3f}")
say("  (intervals in compare_sets.txt are empirical 2.5-97.5 percentiles of 70-subsets drawn from ONE fixed pool; they are not CIs of a population r)")
rng2 = np.random.default_rng(7)
rand155 = [list(rng2.choice(P696, 155, replace=False)) for _ in range(2000)]
rr = np.array([r_(s) for s in rand155]); rh = np.array([rho_(s) for s in rand155])
say(f"  whole-pool Pearson of 2000 random 155-subsets of the eligible pool: mean {rr.mean():.3f} [2.5-97.5%: {np.percentile(rr,2.5):.3f}, {np.percentile(rr,97.5):.3f}]; "
    f"GC2 non-redundant pool {r_(P155):.3f} -> percentile {np.mean(rr < r_(P155))*100:.1f}")
say(f"  same for Spearman: mean {rh.mean():.3f} [{np.percentile(rh,2.5):.3f}, {np.percentile(rh,97.5):.3f}]; GC2 {rho_(P155):.3f} -> percentile {np.mean(rh < rho_(P155))*100:.1f}")
say(f"  dG SD: eligible {d.loc[P696,'dG_exp'].std(ddof=1):.2f}, GC2 {d.loc[P155,'dG_exp'].std(ddof=1):.2f}")

# ---------- C. chains and residues silently dropped by PRODIGY's validate_structure ----------
say("\n== C. chain specification and residues dropped by PRODIGY (HETATM residues, insertion codes) ==")
par = MMCIFParser(QUIET=True); rows = []
for pid in P900:
    pep = m.loc[pid, "peptide"].split(":")[0]; recs = list(m.loc[pid, "receptor"].split(":")[0])
    s = par.get_structure(pid, str(ROOT / "scrape/fixed_cif" / f"{pid}.cif"))[0]
    chains = [c.id for c in s]
    het = {"pep": 0, "rec": 0}; ins = {"pep": 0, "rec": 0}; std = {"pep": 0, "rec": 0}
    for c in s:
        if c.id not in recs + [pep]: continue
        g = "pep" if c.id == pep else "rec"
        for res in c:
            if res.id[0] == "W": continue
            if res.id[0].startswith("H_"): het[g] += 1
            elif res.id[2] != " ": ins[g] += 1
            else: std[g] += 1
    rows.append(dict(pdb_id=pid, n_rec=len(recs), multichar=any(len(c) > 1 for c in chains),
                     all_present=all(c in chains for c in recs + [pep]), pep_in_rec=pep in recs,
                     het_pep=het["pep"], het_rec=het["rec"], ins_pep=ins["pep"], ins_rec=ins["rec"], pep_std=std["pep"]))
C = pd.DataFrame(rows).set_index("pdb_id")
say(f"  receptor chains per complex: {C.n_rec.value_counts().sort_index().to_dict()}; multi-character chain IDs in any structure: {int(C.multichar.sum())}; "
    f"all specified chains present: {int(C.all_present.sum())}/900; peptide chain also listed as receptor: {int(C.pep_in_rec.sum())}")
say(f"  HETATM residues dropped: peptide in {int((C.het_pep>0).sum())} complexes (total {int(C.het_pep.sum())}), receptor in {int((C.het_rec>0).sum())} complexes")
say(f"  insertion-code residues dropped: peptide in {int((C.ins_pep>0).sum())}, receptor in {int((C.ins_rec>0).sum())} complexes (total receptor {int(C.ins_rec.sum())})")
for k, p in (("v1", v1), ("155", P155), ("696", P696), ("900", P900)):
    say(f"    {k}: complexes with any peptide residue dropped {int(((C.loc[p,'het_pep']+C.loc[p,'ins_pep'])>0).sum())}, receptor insertion codes {int((C.loc[p,'ins_rec']>0).sum())}")
aff = (C.het_pep + C.ins_pep) > 0
ok = ~aff
if aff.sum() > 2: say(f"  Pearson in 900: complexes with peptide residues dropped {r_(C.index[aff]):.3f} (n={int(aff.sum())}) vs intact {r_(C.index[ok]):.3f}")
say(f"  units/sign: dG_exp range {d.dG_exp.min():.1f}..{d.dG_exp.max():.1f}; PRODIGY {d.dG_prodigy.min():.1f}..{d.dG_prodigy.max():.1f} kcal/mol (both negative = favorable; PRODIGY dG is temperature-independent, T only for Kd)")

# ---------- D. outliers and v1 uncertainty ----------
say("\n== D. outliers and uncertainty of the v1 estimate ==")
res = d.dG_prodigy - d.dG_exp; z = (res - res.mean()) / res.std()
say(f"  residual mean {res.mean():.2f}, SD {res.std():.2f}; |z|>3: {int((abs(z)>3).sum())} complexes: {', '.join(z[abs(z)>3].index)}")
for k, p in (("900", P900), ("696", P696), ("155", P155), ("v1", v1)):
    keep = [q for q in p if abs(z[q]) <= 3]
    say(f"    {k}: Pearson {r_(p):.3f} -> without |z|>3 {r_(keep):.3f} (n removed {len(p)-len(keep)})")
loo = [r_([q for q in v1 if q != x]) for x in v1]
say(f"  v1 leave-one-out Pearson range {min(loo):.3f}..{max(loo):.3f}; most influential: {v1[int(np.argmin(loo))]} (r without it {min(loo):.3f})")
rng3 = np.random.default_rng(11); bs = [list(rng3.choice(v1, N, replace=True)) for _ in range(5000)]
bsr = [r_(s) for s in bs]; bsh = [rho_(s) for s in bs]
say(f"  v1 bootstrap 95% CI: Pearson {np.percentile(bsr,2.5):.3f}..{np.percentile(bsr,97.5):.3f}; Spearman {np.percentile(bsh,2.5):.3f}..{np.percentile(bsh,97.5):.3f}")

# ---------- E. receptor families in the eligible pool ----------
say("\n== E. receptor families (CD-HIT 40% on eligible single-chain receptor sequences) ==")
fa = TMP / "rec.fa"
with open(fa, "w") as fh:
    for pid in P696:
        fh.write(f">{pid}\n{m.loc[pid,'receptor_seq'].split(':',1)[1].split('|')[0]}\n")
subprocess.run(["cd-hit", "-i", str(fa), "-o", str(TMP / "rec40"), "-c", "0.4", "-n", "2", "-d", "0", "-M", "0", "-T", "4"],
               check=True, capture_output=True)
fam = {}
for blk in (TMP / "rec40.clstr").read_text().split(">Cluster ")[1:]:
    cid = int(blk.split("\n")[0])
    for pid in re.findall(r">(\w{4})\.\.\.", blk): fam[pid] = cid
miss = [p for p in P696 if p not in fam]
for i, p in enumerate(miss): fam[p] = 100000 + i   # not clustered by CD-HIT (e.g. too short) -> own family
F = pd.Series(fam); sizes = F.value_counts()
say(f"  receptors not clustered by CD-HIT, kept as singletons: {miss} (lengths {[len(m.loc[p,'receptor_seq'].split(':',1)[1].split('|')[0]) for p in miss]})")
say(f"  {len(sizes)} families; singletons {int((sizes==1).sum())}; largest sizes {sizes.head(8).tolist()}; "
    f"complexes in families of >=10: {int(sizes[sizes>=10].sum())}/696")
top = sizes.head(6).index
for c in top:
    mem = F[F == c].index; name = m.loc[mem[0], "receptor_func_class"]
    say(f"    family {c}: n={len(mem)} ({name}; e.g. {', '.join(mem[:3])}) dG SD {d.loc[mem,'dG_exp'].std(ddof=1):.2f}, within-family Pearson {r_(mem) if len(mem)>2 else float('nan'):.3f}")
dd = d.loc[P696].copy(); dd["fam"] = F
big = dd.groupby("fam").filter(lambda g: len(g) >= 3)
w_exp = big.dG_exp - big.groupby("fam").dG_exp.transform("mean"); w_pre = big.dG_prodigy - big.groupby("fam").dG_prodigy.transform("mean")
say(f"  within-family (centered) Pearson, families n>=3 ({big.fam.nunique()} fam, {len(big)} complexes): {pearsonr(w_exp, w_pre)[0]:.3f}")
fm = dd.groupby("fam")[["dG_exp", "dG_prodigy"]].mean()
say(f"  between-family Pearson on family means ({len(fm)} families): {pearsonr(fm.dG_exp, fm.dG_prodigy)[0]:.3f}")
rng4 = np.random.default_rng(5)
one = [[rng4.choice(F[F == c].index) for c in sizes.index] for _ in range(2000)]
o_r = [r_(s) for s in one]
say(f"  random one-complex-per-family subsets of the eligible pool (n={len(sizes)}): Pearson mean {np.mean(o_r):.3f} [{np.percentile(o_r,2.5):.3f}, {np.percentile(o_r,97.5):.3f}] "
    f"vs eligible whole {r_(P696):.3f} and GC2 {r_(P155):.3f}")
say(f"  families represented: GC2 {F[P155].nunique()}/{len(sizes)}, v1 {F[v1].nunique()}")
inv = 1 / F[P696].map(sizes)
def wcorr(x, y, w):
    x, y, w = map(np.asarray, (x, y, w)); mx, my = np.average(x, weights=w), np.average(y, weights=w)
    return np.average((x-mx)*(y-my), weights=w) / np.sqrt(np.average((x-mx)**2, weights=w) * np.average((y-my)**2, weights=w))
say(f"  family-size-weighted Pearson of eligible pool (weights 1/size): {wcorr(dd.dG_exp, dd.dG_prodigy, inv.values):.3f}")

# ---------- F. multi-chain complexes ----------
say("\n== F. multi-chain complexes ==")
mc = [p for p in P900 if p not in P696]
say(f"  excluded from eligible: {len(mc)}; of which multi-chain receptor {int((C.loc[mc,'n_rec']>1).sum())}, single-chain {int((C.loc[mc,'n_rec']==1).sum())}")
mcc = [p for p in mc if C.loc[p, "n_rec"] > 1]; sc = P696
for lab, p in (("multi-chain", mcc), ("eligible single-chain", sc)):
    x = d.loc[p]
    say(f"  {lab} (n={len(p)}): Pearson {r_(p):.3f}, mean signed error {(x.dG_prodigy-x.dG_exp).mean():.2f}, mean ICs {x.ICs.mean():.0f}, mean dG_exp {x.dG_exp.mean():.2f}, "
        f"immune {int((m.loc[p,'receptor_func_class']=='immune').sum())}, receptor ins-codes {int((C.loc[p,'ins_rec']>0).sum())}")
ic_lo, ic_hi = d.loc[mcc, "ICs"].quantile([.25, .75])
band = [p for p in sc if ic_lo <= d.loc[p, "ICs"] <= ic_hi]; bandm = [p for p in mcc if ic_lo <= d.loc[p, "ICs"] <= ic_hi]
say(f"  ICs-matched band [{ic_lo:.0f},{ic_hi:.0f}]: signed error single-chain {(d.loc[band].dG_prodigy-d.loc[band].dG_exp).mean():.2f} (n={len(band)}) vs multi-chain {(d.loc[bandm].dG_prodigy-d.loc[bandm].dG_exp).mean():.2f} (n={len(bandm)}); "
    f"dG_exp means {d.loc[band].dG_exp.mean():.2f} vs {d.loc[bandm].dG_exp.mean():.2f}")

# ---------- G. training-set independence ----------
say("\n== G. PRODIGY training set (haddocking/prodigy tests/test_data/dataset.json, 81 complexes) ==")
tr = json.load(open(HERE / "prodigy_training_dataset81.json"))
tids = sorted(k.lower() for k in tr); bm = set((HERE / "training_check_BM5.5_complex_ids.txt").read_text().split())
say(f"  {len(tids)} complexes; in docking benchmark 5.5 complex list: {len(set(tids) & bm)}/81; missing: {sorted(set(tids) - bm)}")
say(f"  PDB IDs shared with our 900: {sorted(set(tids) & set(P900))}")
tr_r = pearsonr([v['DG'] for v in tr.values()], [v['ba_val'] for v in tr.values()])[0]
say(f"  sanity: Pearson DG vs ba_val in the training file {tr_r:.3f} (paper reports r=0.73)")
tfa = TMP / "train.fa"; nseq = 0; nofasta = []
with open(tfa, "w") as fh:
    for k, v in tr.items():
        want = set(v["Interacting_chains"].replace(":", ""))
        try:
            txt = urllib.request.urlopen(f"https://www.rcsb.org/fasta/entry/{k}", timeout=60).read().decode()
        except Exception:
            nofasta.append(k); continue
        for hdr, seq in re.findall(r">([^\n]+)\n([A-Z\n]+)", txt):
            ch = set(re.findall(r"auth ([A-Za-z0-9])\]", hdr)) or set(re.findall(r"(?:Chains?|,)\s*([A-Za-z0-9])\b", hdr.split("|")[1]))
            if ch & want:
                fh.write(f">{k}_{''.join(sorted(ch & want))}\n{seq.replace(chr(10),'')}\n"); nseq += 1
ofa = TMP / "ours.fa"
with open(ofa, "w") as fh:
    for pid in P900:
        for part in m.loc[pid, "receptor_seq"].split("|"):
            ch, seq = part.split(":", 1); fh.write(f">{pid}_{ch}\n{seq}\n")
subprocess.run(["cd-hit-2d", "-i", str(tfa), "-i2", str(ofa), "-o", str(TMP / "hom"), "-c", "0.4", "-n", "2", "-d", "0", "-M", "0", "-T", "4", "-s2", "0", "-aS", "0.5"],
               check=True, capture_output=True)
hom = defaultdict(set)
trnames = set(re.findall(r">(\S+)", tfa.read_text()))
for blk in (TMP / "hom.clstr").read_text().split(">Cluster ")[1:]:
    names = re.findall(r">(\S+?)\.\.\.", blk)
    tr_n = [n for n in names if n in trnames]; our = [n for n in names if n not in trnames]
    for o in our:
        for t_ in tr_n: hom[o.rsplit("_", 1)[0]].add(f"{t_}<-{o.rsplit('_',1)[1]}")
H = sorted(hom)
say(f"  entries without RCSB FASTA (obsolete/superseded): {nofasta}")
say(f"  training chains fetched: {nseq}; our complexes with any chain >=40% identical (CD-HIT-2D) to a training chain (receptor chains only; >=50% of receptor chain aligned): {len(H)} "
    f"(v1 {len(set(H)&set(v1))}, GC2 {len(set(H)&set(P155))}, eligible {len(set(H)&set(P696))}, 900 {len(H)})")
for p in H[:12]: say(f"    {p} ~ {sorted(hom[p])[:3]} | {m.loc[p,'receptor_func_class']}")
if H:
    nh = [p for p in P696 if p not in H]
    say(f"  eligible pool Pearson without homologs of training: {r_(nh):.3f} (with: {r_(P696):.3f}); v1 without homologs: {r_([p for p in v1 if p not in H]):.3f}")
(HERE / "review_checks.txt").write_text("\n".join(OUT) + "\n")

# ---------- H. redundancy filtering vs representative choice (best resolution kept) ----------
say("\n== H. representative choice: redundancy filters keep the best-resolution entry (NMR last) ==")
resf = pd.to_numeric(m["resolution"], errors="coerce")
def tier(p):
    r = resf[p]; return "NMR/NA" if np.isnan(r) else ("<=2.0" if r <= 2.0 else ">2.0")
T = pd.Series({p: tier(p) for p in P900})
for k, p in (("eligible", P696), ("GC2", P155), ("v1", v1)):
    say(f"  {k}: {T[p].value_counts().to_dict()}  median resolution {resf[p].median():.2f}")
for t in ("<=2.0", ">2.0", "NMR/NA"):
    q = [p for p in P696 if T[p] == t]
    say(f"  eligible pool, tier {t}: n={len(q)}, Pearson {r_(q):.3f}, Spearman {rho_(q):.3f}, signed error {(d.loc[q].dG_prodigy-d.loc[q].dG_exp).mean():.2f}")
ids_tm = (ROOT / "scrape/outputs/tm_score_ids.txt").read_text().split()
M = np.load(ROOT / "scrape/outputs/tm_score_matrix.npz")["matrix"]; ix = {p: i for i, p in enumerate(ids_tm)}
par_ = {p: p for p in P696}
def find(a):
    while par_[a] != a: par_[a] = par_[par_[a]]; a = par_[a]
    return a
def union(a, b): par_[find(a)] = find(b)
for c in sizes.index:
    mem = list(F[F == c].index)
    for q in mem[1:]: union(mem[0], q)
el = [p for p in P696 if p in ix]
sub = M[np.ix_([ix[p] for p in el], [ix[p] for p in el])]
ii, jj = np.where(np.triu(sub, 1) >= 0.7)
for a, b in zip(ii, jj): union(el[a], el[b])
J = pd.Series({p: find(p) for p in P696}); js = J.value_counts()
say(f"  joint clusters (receptor seq 40% OR TM>=0.7): {len(js)} (GC2 has 155; difference due to peptide-identity filter/greedy order); not in TM matrix: {len(P696)-len(el)}")
rng5 = np.random.default_rng(9)
rand_rep = [[rng5.choice(J[J == c].index) for c in js.index] for _ in range(1000)]
best_rep = [min(J[J == c].index, key=lambda p: (np.isnan(resf[p]), resf[p] if not np.isnan(resf[p]) else 99)) for c in js.index]
rr_ = [r_(s) for s in rand_rep]
say(f"  one RANDOM complex per joint cluster: Pearson mean {np.mean(rr_):.3f} [{np.percentile(rr_,2.5):.3f}, {np.percentile(rr_,97.5):.3f}]")
say(f"  one BEST-RESOLUTION complex per joint cluster: Pearson {r_(best_rep):.3f} (percentile vs random reps {np.mean(np.array(rr_) < r_(best_rep))*100:.1f}); GC2 {r_(P155):.3f}")
say(f"  overlap best-resolution reps with GC2: {len(set(best_rep) & set(P155))}/{len(best_rep)}")
(HERE / "review_checks.txt").write_text("\n".join(OUT) + "\n")

# ---------- I. Kennard-Stone dimensions overlap with PRODIGY inputs ----------
say("\n== I. KS selection dimensions (dG, pep_len, rec_len, n_contacts) vs PRODIGY inputs ==")
nc = pd.to_numeric(m["n_contacts"], errors="coerce")
say(f"  Pearson(n_contacts, PRODIGY ICs) in 900: {pearsonr(nc[P900], d.loc[P900,'ICs'])[0]:.3f}; Pearson(ICs, dG_prodigy): {pearsonr(d.ICs, d.dG_prodigy)[0]:.3f}")
for lab, sets in (("v1", [v1]), ("matched 155", mat["155"]), ("matched 696", mat["696"]), ("unmatched 696", unm["696"])):
    say(f"  {lab}: SD ICs {np.mean([d.loc[s,'ICs'].std(ddof=1) for s in sets]):.1f}, SD n_contacts {np.mean([nc[s].std(ddof=1) for s in sets]):.1f}, "
        f"SD dG_prodigy {np.mean([d.loc[s,'dG_prodigy'].std(ddof=1) for s in sets]):.2f}")
(HERE / "review_checks.txt").write_text("\n".join(OUT) + "\n")
