# Exact reliability evaluation of multistate flow networks under simultaneous cost and distance constraints

Computational companion to the research article by **Majid Forghani-elahabad**, Federal University of ABC (UFABC), Brazil.

- ORCID: [0000-0003-1691-7633](https://orcid.org/0000-0003-1691-7633)
- Contact: m.forghani@ufabc.edu.br
- Repository release: v1.0.0; experimental implementation: Version 2.
- Archived experiments: 28 November 2026.

## Scope

This repository provides exact lower-boundary enumeration for multistate flow networks with integral capacities, per-unit transmission costs and path-length limits. The principal residual-search method (Our-REC) and the lexicographical alternatives (Our-CAT and Q-Full) share exact preprocessing and minimality verification. Independent implementations of published methods and their compatible adaptations are included. The experiments measure complete boundary enumeration, not the downstream union-probability calculation.

## Contents

| Path | Contents |
|---|---|
| `joint_mfn_experiments/` | Frozen Version 2 solvers, generators, instances, runner, summary tools and verification suite |
| `results/` | Original full-study manifests, exact inputs, job plans, raw records and summaries |
| `experimental_tables/` | Derived CSV and LaTeX tables and performance-profile figure used in the article |
| `analyze_full.py` | Audit of archived runs and regeneration of tables and figure |
| `verify_benchmark.py`, `verify_reliability_example.py` | Independent checks of illustrative networks and probabilities |
| `verify_cat_charges.py` | Diagnostic checks of the charging argument in Appendix A |
| `CITATION.cff` | Citation metadata |
| `SHA256SUMS.txt` | Integrity hashes of distributed files |

The experiment folder contains detailed method mappings in `SOURCES.md`, configuration definitions and counter descriptions in `README.md`, and verification results in `VERIFICATION.txt`.

## Installation

Python 3.11 or later is required. The experiments reported in the article used Anaconda Python 3.14.6, NetworkX 3.6.1, Windows 11 Pro (64-bit), an Intel Core i5-12500 processor (3.00 GHz, 12 logical processors) and 32 GB RAM. Solvers run sequentially.

From the repository root:

```sh
python -m pip install -r requirements.txt
```

## Reproduce the published analysis without rerunning experiments

```sh
python analyze_full.py results rebuilt_tables --code joint_mfn_experiments
```

The analysis validates job plans, source hashes, completion records and output agreement, then writes all derived tables and the performance-profile PDF into `rebuilt_tables/`. The original data remain untouched. Figure PDF metadata and numerical CSV formatting can vary with library versions.

## Verify correctness

From the repository root:

```sh
python joint_mfn_experiments/selftest.py
python joint_mfn_experiments/verify_cat.py
python joint_mfn_experiments/verify_reductions.py
python joint_mfn_experiments/verify_benchmark.py
python verify_reliability_example.py
python verify_cat_charges.py
```

The independent exhaustive-state and bounded-sum tests complement, rather than replace, the mathematical proofs. Boundary digests establish agreement among completed network runs; they do not certify uncompleted outputs. Generator checksums are diagnostic, with separate exhaustive ordered-sequence checks in the verification suite.

## Repeat the timed studies

Run from the repository root, using fresh output directories outside the archived `results/` tree:

```sh
python joint_mfn_experiments/run.py --study main --profile full --repeats 1 --timeout 60 --output reruns/results_main_v2
python joint_mfn_experiments/run.py --study ablation --profile full --repeats 3 --timeout 60 --output reruns/results_ablation_v2
python joint_mfn_experiments/run.py --study generators --profile full --repeats 3 --timeout 60 --output reruns/results_generators_v2
python analyze_full.py reruns rerun_tables --code joint_mfn_experiments
```

The default seed is 20261126. Each command runs separately; interruption can be resumed with the identical command plus `--resume`. Recorded timeouts are not automatically retried. A smaller setup run is available:

```sh
python joint_mfn_experiments/run.py --study main --profile smoke --methods our-cat,our-rec,ab-q-full --repeats 1 --timeout 30 --output smoke_run
```

## Archived results

| Study | Instances or systems | Executions | Completed | Timeouts |
|---|---:|---:|---:|---:|
| Main | 1,041 | 5,970 | 5,562 | 408 |
| Ablation | 156 | 5,148 | 4,536 | 612 |
| Generators | 23 | 207 | 207 | 0 |
| Total | | 11,325 | 10,305 | 1,020 |

No errors, missing jobs or output disagreements were recorded. The main group comprises 577 jointly constrained DAG cases, 127 distance-only cases, 75 cost-only cases and 262 general-network cases. Coverage uses the full applicable case set; paired speedups use commonly completed cases with stated timing thresholds. General-network comparisons are internal comparisons, not rankings against incompatible published methods. Timing and coverage depend on the computing environment and implementation.

## Citation

Majid Forghani-elahabad (2026). *Exact reliability evaluation of multistate flow networks under simultaneous cost and distance constraints*. Computational reproducibility package, v1.0.0.

The article is identified by its title without assigning a journal publication status or DOI to the manuscript.
