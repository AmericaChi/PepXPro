# Manuscript analyses

Scripts that produce the analyses reported in the PepXPro manuscript and its Supporting
Information. They are kept separate from the pipeline (`scrape/`, `genSample/`, `pepxpro_benchmark/`)
because they are one-off audits of an existing release rather than part of dataset
generation: none of them re-runs the pipeline or modifies its outputs.

## Before running

All of these read the outputs of a completed pipeline run. Generate them first:

```bash
conda activate pepxpro
pepxpro scrape -v                                   # -> scrape/outputs/, scrape/fixed_cif/
pepxpro benchmark make --profile GC2 --version v1   # -> pepxpro_benchmark/v1/
```

The scrape step needs a PDBbind index file (`INDEX_general_PL.2020R1.lst`), which is **not**
distributed with this repository. Download it from https://www.pdbbind-plus.org.cn after
registering, and place it in `scrape/inputs/`. See the main README for details.

Every script resolves the repository root from its own location, so run them from anywhere.
Most are independent of one another; the exception is the PRODIGY chain, which must be run
in the order given below.


```bash
python analysis/manuscript/clash_audit.py
```

Each writes its results next to itself as `.txt` (summary) and, where applicable, `.tsv`
(per-entry detail). Those outputs contain PDB identifiers together with PDBbind-derived
values, so they are not tracked in this repository.

Extra requirements beyond the `pepxpro` environment:

| Script | Needs |
|---|---|
| `run_prodigy.py` | `prodigy-prot` 2.5.1 (`python -m pip install prodigy-prot==2.5.1`) |
| `receptor_annotations.py` | network access to the RCSB and UniProt REST APIs |
| `review_checks.py` | `cd-hit` and `cd-hit-2d` on `PATH` |
| `make_supp_figure.py` | `matplotlib` (already in the environment) |

## What each script does

### Structure quality

| Script | Question it answers |
|---|---|
| `clash_audit.py` | Severe steric clashes involving PDBFixer-reconstructed atoms, by dataset. |
| `clash_audit_control.py` | Same criterion on deposited–deposited atom pairs, as a baseline. |
| `interface_reconstructed.py` | How many reconstructed residues sit at the interface (heavy atom within 4.5 Å of the partner). |
| `amber14_param_check.py` | Confirms every curated structure can be parameterized with AMBER14 in OpenMM. |

### Disulfides and cyclic peptides

| Script | Question it answers |
|---|---|
| `disulfide_audit.py` | Validates the geometric disulfide assignment against the deposited connectivity. |
| `disulfide_export_check.py` | Confirms disulfides survive structure export and protonation. |

### Assemblies and interfaces

| Script | Question it answers |
|---|---|
| `pocket_truncation.py` | Whether the smallest-assembly rule truncates any binding pocket, by comparing every available biological assembly. |

### Benchmark construction

| Script | Question it answers |
|---|---|
| `tolerance_interval.py` | Interval of the relative diversity tolerance that selects the same benchmark size. |
| `v1_pairwise.py` | Maximum pairwise peptide sequence identity and receptor TM-score. |
| `motif_audit.py` | Peptide pairs sharing an identical segment of four or more residues, and whether it lies at both interfaces. |
| `receptor_annotations.py` | Receptor functional classes from UniProt keywords, Pfam domains and EC numbers. |
| `benchmark_overlap.py` | PDB ID overlap with LEADS-PEP, PepPro, PepPCBench and Wang et al. |
| `attrition_table.py` | Entry attrition through every curation filter, per source. |
| `quick_stats.py` | Kd/Ki counts, temperature imputation, cyclic peptides, reconstructed residues, NMR entries. |

`benchmark_overlap.py` needs the PDB ID lists of the published benchmarks it compares
against. They are not included here; take them from the corresponding papers and save them
as CSV with one identifier per line.

`tolerance_interval.py` takes two arguments — the optimizer module and its stored results:

```bash
python analysis/manuscript/tolerance_interval.py \
    pepxpro_benchmark/scripts/01_optimize_benchmark.py \
    pepxpro_benchmark/optimization/results.tsv
```

### Downstream evaluation with PRODIGY

Run in this order:

| Order | Script | What it does |
|---|---|---|
| 1 | `run_prodigy.py` | Predicts ΔG for the 900 curated complexes; writes `prodigy_900.tsv`. |
| 2 | `compare_sets.py` | Compares Benchmark v1 against random and ΔG-matched subsets of the same size. |
| 3 | `ks_control.py` | Applies the same Kennard-Stone selection to pools with and without redundancy filtering. |
| 4 | `review_checks.py` | Checks sequence overlap with the PRODIGY training set and the independence of the comparisons. |
| 5 | `make_supp_figure.py` | Produces the supplementary figure and the reported numbers. |

Steps 2–5 all read `prodigy_900.tsv`, so step 1 must finish first. The methodology is
described in S1 Text of the manuscript.

## Where each analysis appears

| Part of the paper | Script |
|---|---|
| Results — curated pool composition (affinity types, temperature, cyclic peptides, reconstructed residues, NMR entries) | `quick_stats.py` |
| Results — disulfide connectivity validated against the deposited annotations | `disulfide_audit.py` |
| Results — disulfides preserved through export, protonation and AMBER14 templating | `disulfide_export_check.py`, `amber14_param_check.py` |
| Results — reconstructed residues lying at the interface | `interface_reconstructed.py` |
| Results — maximum pairwise peptide identity and receptor TM-score in Benchmark v1 | `v1_pairwise.py` |
| Discussion — residual steric clashes, and the deposited-atom baseline | `clash_audit.py`, `clash_audit_control.py` |
| Discussion — binding-pocket integrity across all biological assemblies | `pocket_truncation.py` |
| Table 2 — PDB overlap with published benchmarks | `benchmark_overlap.py` |
| S1 Text, S6 Fig — downstream evaluation with PRODIGY | `run_prodigy.py`, `compare_sets.py`, `ks_control.py`, `review_checks.py`, `make_supp_figure.py` |
| S2 Text — sensitivity of benchmark selection | `tolerance_interval.py` |
| S3 Text — receptor functional classification | `receptor_annotations.py` |
| S4 Table — entry attrition through the curation filters | `attrition_table.py` |
| S5 Table — peptide pairs sharing an identical segment | `motif_audit.py` |

## Reproducibility

These scripts read a dataset release and summarize it; they do not sample or randomize
anything that affects the published datasets. Where a script draws random subsets
(`compare_sets.py`, `ks_control.py`, `review_checks.py`), the seed is fixed in the script, so
repeated runs give identical numbers.
