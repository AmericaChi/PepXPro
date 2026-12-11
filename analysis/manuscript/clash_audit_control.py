"""Control for clash_audit.py: same clash criterion applied to deposited-deposited heavy-atom pairs in Benchmark v1.
Usage: conda activate pepxpro && python clash_audit_control.py  (prints the result; stored in clash_audit_control.txt)"""
import sys, csv
from pathlib import Path
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
import clash_audit as ca
import numpy as np
from openmm.app import PDBxFile
import openmm.unit as u
from scipy.spatial import cKDTree
asm={}
for f in ("filtered_systems.tsv","filtered_systems_PPIKB.tsv","filtered_systems_pepbi.tsv"):
    for r in csv.DictReader(open(ca.SCRAPE/"outputs"/f),delimiter="\t"):
        if r["accepted"]=="Y": asm[r["pdb_id"]]=r["assembly_num"]
ids=[r["pdb_id"] for r in csv.DictReader(open(ca.SETS["Benchmark v1"]),delimiter="\t")]
tot={"mild":0,"moderate":0,"severe":0}; natoms=0; cx_sev=0
for pid in ids:
    px=PDBxFile(str(ca.SCRAPE/"fixed_cif"/f"{pid}.cif")); top=px.topology
    pos=np.array(px.getPositions(asNumpy=True).value_in_unit(u.angstrom))
    heavy=[a for a in top.atoms() if a.element is not None and a.element.symbol in ca.RADII]
    hidx=np.array([a.index for a in heavy]); xyz=pos[hidx]
    built=cKDTree(ca.input_coords(pid,asm[pid])).query(xyz,distance_upper_bound=2e-3)[0]==np.inf
    orig=np.where(~built)[0]; natoms+=len(orig)
    within=ca.exclusions(top,0); r=np.array([ca.RADII[a.element.symbol] for a in heavy])
    t=cKDTree(xyz[orig]); sev=0
    for ii,jj in t.query_pairs(r=2*1.8-0.4):
        i,j=orig[ii],orig[jj]
        if hidx[j] in within(hidx[i]): continue
        ov=r[i]+r[j]-np.linalg.norm(xyz[i]-xyz[j])
        if heavy[i].element.symbol in ca.POLAR and heavy[j].element.symbol in ca.POLAR: ov-=ca.HBOND_ALLOW
        if ov>=0.4:
            c="severe" if ov>=0.9 else ("moderate" if ov>=0.5 else "mild"); tot[c]+=1; sev+=c=="severe"
    cx_sev+=sev>0
print("deposited-deposited heavy atoms:",natoms,tot,"per1000:",round(1000*sum(tot.values())/natoms,2),"complexes with severe:",cx_sev)
