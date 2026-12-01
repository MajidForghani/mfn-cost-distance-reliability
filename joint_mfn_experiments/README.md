# Experimental implementation (Version 2)

The root README provides installation and reproduction commands. The implementation uses exact integer capacities, lengths and costs, and returns distinct minimal capacity vectors. Source and sink are numbered 0 and n−1.

## 2. Main experimental design

| Suite | Default methods | Interpretation |
|---|---|---|
| joint_dag | our-cat, our-rec, ab-q-full, xu24-cf, xu24-ci, xu21-d, niu22-df | Identical joint problem, adaptations of literature methods |
| distance_only | our-cat, our-rec, ab-q-full, xu24 | Published distance-only formulation; B=d*sum(C) guarantees nonbinding budget |
| cost_only | our-cat, our-rec, ab-q-full, xu21, niu22 | Published budget-only formulations; lambda=sum(L) guarantees nonbinding distance |
| general | our-cat, our-rec, ab-q-full, joint-ref | Cyclic directed/undirected exact verification and internal comparison; not a literature ranking |

The literature comparisons are restricted to directed DAGs, including when the cost-only algorithms have broader original directed applicability. On DAGs any feasible path-induced load of value d is an ordinary minimal capacity vector (positive support is acyclic). Consequently cost-first or distance-first filtering of minimal boundaries is valid. On general networks, cycle rejection would be incorrect for our joint boundary; a cyclic candidate can be minimal. The reference `joint-ref` is full path enumeration + legacy bounded sums + complete load reconstruction + dominance; it is not advertised as a published algorithm.

| Profile | Main cases / jobs per repeat | Ablation cases / jobs | Generator cases / jobs |
|---|---:|---:|---:|
| smoke | 66 / 367 | 30 / 330 | 13 / 39 |
| pilot | 199 / 1192 | 56 / 616 | 15 / 45 |
| full | 1041 / 5970 | 156 / 1716 | 23 / 69 |

Default seed and topology repetitions. Full main: 577 joint DAG, 127 distance-only, 75 cost-only, 262 general. Q-Full is the same `ab-q-full` configuration in the ablation, not a new literature baseline. It replaces only CAT with Q. The expanded corpus retains the original synthetic DAG draws, adds cyclic/undirected cells with 12 and 14 nodes and internally disjoint two-arc routes (6, 10, 14 paths). Published networks retain original topology, capacity and distance; costs are synthetic deterministic integers. Additional budgets are witness cost plus floor(1/4, 1/2, or 3/4 of the difference between the relaxed maximum cost and witness cost). The relaxed maximum ignores shared arc capacities and is computed greedily before timing. These are not exact boundary-cost quantiles. Failed greedy packing is not proof of infeasibility. Identical ordered inputs within each suite are deduplicated, with aliases preserved in metadata. Across suites, duplicates may remain for distinct comparison purposes. Ablation uses predetermined subsets and only the middle additional budget. All selection is independent of measured solver performance. See `instances.py` and `instances.jsonl` for exact inputs.

Timing (Version 2): first solve below 10 ms triggers independent fresh solves until 150 ms measured solve time or 256 solves, whichever comes first. The reported elapsed and CPU times are per-solve means within that batch; counters refer to the first solve, all repeated counts/digests are checked. No cached paths/results; subprocess startup, offline calibration and final digest excluded from solve time but included in the hard subprocess timeout where applicable. Repetitions are fresh subprocesses. For generators the independent DP count is outside measured time. Version 1 runs are incompatible with Version 2 resumption. Main 5970 jobs, ablation 5148 jobs, generators 207 jobs with the reported protocol (11325 total; worst-case timeout allowance 188.75 hours, not an estimated runtime).

## 3. Literature implementation fidelity and choices

See `SOURCES.md` for detailed source-to-code mapping. These are independent Python implementations, not original author programs. All literature baselines use independent conventional enumeration or minimum-cost flow, **never the proposed CAT**. Xu2024 allows the older Forghani-elahabad–Mahdavi-Amiri bounded-sum algorithm (implemented as `fb`). Xu2021 uses Knuth Q; our translation handles zero bounds and a pointer boundary case from the accessible pre-fascicle draft. `niu22` uses NetworkX's integer capacity-scaling min-cost flow as an exact solver for the lower-bound-shifted circulation model, rather than claiming to reproduce the enhanced Orlin subroutine. Exact tuple equality and hashing avoid the floating-point fingerprint collision risk of Xu2021; source-group duplicate separation is retained. Shared ordinary path enumerator, deterministic arc order, and no unnecessary repeated DAG cycle checks are deliberate equivalent implementation choices. Xu24 redundancy checks use two graph-wide shortest-path searches rather than per-arc deletions because the prefix/suffix cannot traverse the removed arc in a DAG. Xu grouped enumeration streams combinations and caches at most 20,000 small group load vectors (no truncation of enumeration). Xu-CI additionally prunes partial joins violating nonnegative budget or shared capacities. Niu22-DF enumerates cost-only boundaries first, then independently tests distance-feasible integral path decomposition in each boundary state; it is exact on DAGs and not a native joint minimum-cost circulation algorithm. No claim that adaptation performance equals a published implementation. All methods keep the full original arc coordinate space, including removed arcs set to zero.

## 4. Ablation (matched comparisons)

The same predetermined subset is used for all 11 configurations. Comparison labels and toggles are in `algorithms.CONFIGS`.

| Label | Generator / search | Arc/cost verification | Exact preprocessing | Direct path generation | Selective minima |
|---|---|---|---|---|---|
| ab-fb-dense | FB | reconstruct | no | no | no |
| ab-fb-inc | FB | incremental | no | no | no |
| ab-q-inc | Q | incremental | no | no | no |
| ab-cat-raw | CAT | incremental | no | no | no |
| ab-cat-bound | CAT | incremental | yes | no | no |
| ab-cat-path | CAT | incremental | yes | yes | no |
| our-cat | CAT | incremental | yes | yes | yes |
| ab-q-full | Q | incremental | yes | yes | yes |
| ab-rec-raw | residual search | residual | no | no | yes |
| ab-rec-reduced | residual search | residual | yes | yes | yes |
| our-rec | residual search + suffix cost bound | residual | yes | yes | yes |

There are 11 rows/configurations (including both proposed variants). 'No preprocessing' still applies the mandatory distance filter and ordinary bounds min(CP,d); it does not change the problem. All methods share the DAG minimality shortcut; selective minima only affects general cyclic/undirected cases. Suggested contrasts: FB-dense vs FB-inc (incremental maintenance); FB-inc/Q-inc vs CAT-raw (generator); CAT-raw vs CAT-bound (exact variable/cost reductions); CAT-bound vs CAT-path (direct path generation); CAT-path vs our-cat (selective minima); Q-full vs our-cat (generator under all reductions); rec-raw vs rec-reduced (combined preprocessing/path generation); rec-reduced vs our-rec (remaining-cost pruning). Do not attribute combined toggles to one mechanism. The generator study compares FB, Q, CAT on identical bounded systems and weighted delta callbacks, without dense vector copies or feasibility verification. Count checked independently by coefficient DP; generator checksum is diagnostic, **not** cryptographic proof of equal sequences. Exhaustive selftest explicitly compares ordered sequences and callbacks. Counts include initialization and actual callbacks (including possible FB cleanup during termination), not just asymptotic operations.

## 5. Output and analysis

Each archived or newly generated study directory contains:

* `manifest.json`: Python/NetworkX/OS information, seeds, limits, repeat count, code hashes and plan digest.
* `instances.jsonl`: all inputs, capacities, lengths, costs and calibration metadata.
* `plan.jsonl`: every scheduled method/instance/repeat.
* `results.csv`: one row per recorded attempt, status, runtime, output count and SHA-256 digest of sorted boundary vectors; internal stage timers and work counters.
* `coverage.csv`: solved, timeout, error, missing, and mismatch counts (case-level, all repeats required).
* `mismatches.csv`: count or digest disagreements among successful results for the same case (including repeats). Investigate any nonempty file before performance conclusions.
* `performance_profiles.csv`: Dolan–Moré profile points, grouped by study and suite, with explicit denominator. Completed rectangular comparison sets only; mismatches and unfinished cases excluded, errors/timeouts receive infinite ratio. Cases unsolved by all remain in denominator.
* `pairwise_speedups.csv`: geometric mean of reference time divided by method time, on jointly solved cases only, with 0/0.01/0.1 s minimum time thresholds; not a measure of coverage.

To regenerate summaries after an interrupted run:

```powershell
python summarize.py results_main
```

Timing is measured using perf_counter and process_time around complete boundary enumeration (includes graph/path generation, preprocessing, verification and dedup). Imports, test generation and final deterministic output hashing are excluded from the measured solve time. The hard wall timeout includes process startup, import and final hashing, so an algorithm that finishes just below the nominal limit can still time out. `parent_wall_s` records this separately. No completed partial answer is emitted for a timed-out process. Python process startup can dominate trivial cases, so compare measured solve time, not parent time, for speedups. Work counters are instrumented inside the timed code and can introduce method-dependent overhead. Do not interpret these as optimized native-language performance. Peak memory is not measured in this release. Generator timings include the matched callback consumer. For robust claims, report coverage, paired timings with minimum-time thresholds, phase timings, and counts by family and constraint regime. No reliability probability calculation is timed: all methods produce the same input for a shared downstream union-probability solver, so this experiment isolates the principal d-MP enumeration task.

`visited_allocations` counts completed bounded allocations (for recursive methods, reached leaves only); `group_visits` counts subsystem solutions actually generated; `group_combinations` counts complete joins, not all partial states; `search_nodes` and `pruned_nodes` depend on solver representation, so compare only meaningfully aligned counts. `feasible_scope=distance` indicates Xu24/CF counts before budget filtering; `feasible_scope=cost` indicates Niu cost-only intermediate results. Niu does not enumerate path flow vectors, so allocation and path counts are blank; `flow_solves`, `initial_boxes`, `distance_tests`, `distance_search_states` are relevant instead. `distinct_candidates` for Niu-DF or Xu-CF is the prefilter count. `output_count` is always the final boundary size and is the comparable metric. Some zero counters indicate unused instrumentation, not necessarily zero mathematical work. `eligible_paths` after direct path pruning counts distance-eligible paths actually generated, not the unpruned total. Path counts and generation times are not comparable to Niu (no initial path enumeration). 

## 6. Verification and limitations

Run `python selftest.py` before experiments. `VERIFICATION.txt` reports the checks executed during package preparation. The included `verify_cat.py`, `verify_reductions.py`, `verify_benchmark.py` can be executed separately. The selftest covers all timed implementations on small networks and verifies published exact vectors, not just counts. Published examples use the full original arc order. The full benchmark, ablation and generator studies are archived in `../results/`. No performance superiority or broad literature novelty is claimed from these checks. This is a reproducible instrumented Python research implementation; not author-provided source, not a byte-for-byte reproduction of MATLAB timings, and not yet independently peer-reviewed. For larger custom graphs with thousands of vertices or source groups, Python recursion limits may affect path enumeration or group joining; report errors, do not count them as valid completed outputs. Memory-heavy instances may also fail; the runner records process errors. Probability distributions are not needed for enumeration and are not included in the generated cases. 
