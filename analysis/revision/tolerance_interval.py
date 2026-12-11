"""Exact tolerance interval selecting N=70 (Reviewer 2, Major 6). Reuses _select_winner/_local_composite from 01_optimize_benchmark.py on the stored optimization/results.tsv (no re-run).
Usage (from pepxpro_benchmark/scripts): python <this> 01_optimize_benchmark.py ../optimization/results.tsv"""
import csv, importlib.util, sys
spec = importlib.util.spec_from_file_location("opt", sys.argv[1]); opt = importlib.util.module_from_spec(spec); spec.loader.exec_module(opt)
rows = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
for r in rows:
    for k, v in r.items():
        try: r[k] = float(v) if k not in ("config_id","row_id","label","config_name","rec_preset","pep_preset","method","dims_id","dims") else v
        except ValueError: r[k] = None
print("rows", len(rows), "winner(2%)", opt._select_winner(rows))
sub = opt._local_composite([r for r in rows if r["config_id"] == "GC2"])
c = sorted([r for r in sub if r["method"] == "kennard-stone" and r["dims_id"] == "D2"], key=lambda r: r["N"])
dmax = max(r["D_local"] for r in c)
print("max diff D_local vs D_composite:", max(abs(r["D_local"] - r["D_composite"]) for r in sub))
for r in c: print(int(r["N"]), repr(r["D_local"]), f"{100*(1-r['D_local']/dmax):.4f}% below max")
d = {int(r["N"]): r["D_local"] for r in c}
lo = 1 - d[70] / dmax; hi = 1 - max(v for n, v in d.items() if n > 70) / dmax
print(f"N=70 selected for tolerance in [{100*lo:.4f}%, {100*hi:.4f}%)")
for t in (0.0, 0.013, 0.0134, 0.02, 0.03, 0.0302, 0.031): print(t, opt._select_winner(rows, tolerance=t)["N"])
