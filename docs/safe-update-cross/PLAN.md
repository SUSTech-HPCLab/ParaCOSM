# ParaCOSM cross-dataset plan

Window 2026-12-27 23:57:43 to 2026-12-28 03:57:43 UTC. Target branch `codex/safe-update`. Reference `0bbce27b86b210a0e85a0250d3d99b056f50ea12`. The primary comparison holds the parallel_graphflow Safe Update semantics and 16/32 physical threads fixed. No Version ID or dataset or query ID switches.

## Scope

Follow [ParaCOSM, ICPP 2025](https://doi.org/10.1145/3754598.3754603) §4.2 and §5.1–5.3. Use the four graph families, 6 to 10 vertices, up to 100 query files per cell and incremental matching time excluding data loading and Graphflow preprocessing. Record arithmetic means as well as paired speed ratios. The paper sampled 10% insertions, allowed an hour per query and compared more algorithms and thread counts on Xeon 8380. Here the comparison is between revisions of the same engine on Xeon 8160, with much shorter screening deadlines. Treat censored pairs separately. A short stream is diagnostic only.

* Amazon, LiveJournal and LSBench use the available base graphs and insertion files. Use all files in each size (all available random walk classes for LSBench).
* Orkut-R is a derived test. Verify the 7,338,348 labelled deletions in both directions, remove them and reverse the sequence for insertion. Sample 34 tree, 33 sparse and 33 dense files per size by SHA-256 order of their relative paths. Do not silently turn a labelled multigraph query into a simple query. Report the simple connected population separately. A supplementary loader-normalized population can use Graph::AddEdge first-edge-wins semantics with explicit disclosure.
* Order each cell by SHA-256 of pcsm-cross-v1/ plus relative path. Ranks 0–9 are for exploration, 10–99 are reserved for evaluation. Hold out files, not necessarily distinct isomorphism classes. Record disconnected and non-simple inputs. Do not replace slow queries. If time is constrained, take contiguous rank ranges per cell, not the fastest files.
* Group by file, original stream length, mode, thread count, repeat, executable hash and CPU lane. Within a pair alternate order across queries and repetitions. A 16-thread team occupies one socket, a 32-thread team uses 16 cores on each of two sockets. Pin four simultaneous lanes to disjoint sockets. Include startup, classification, adjacency construction and writeback in incremental time. Include only matching calls in the budget alarm. Measure search and exposed write time separately from the possibly overlapping writer span.
* Compare completed cases by consumed and applied edges, positive and negative counts, changed updates and final graph size. Validate traces, labels and complete committed adjacency on a subset and use independent small graph checks. Preserve the CLI per-update cap UINT_MAX. Report censored outcomes and failures independently of timing ratios.

## Milestones (UTC)

1. 23:57–00:27. Audit inputs and paper, cache exact loader output for repeated trials, screen full streams at 16/32 threads. Check equivalence with ordinary CLI.
2. 00:27–01:27. Explore compact labels, selective typed adjacency, prefix replay, skew and synchronization. Compare against unchanged reference on pilot files. Drop unsafe or consistently slower variants.
3. 01:27–03:12. Freeze the candidate, interleave runs at both thread counts, expand the test matrix and check correctness. Keep short-prefix diagnostics separate.
4. 03:12–03:57. Investigate regressions with repetitions and targeted validation, publish reproducible scripts, raw measurements, conclusions and limitations. Verify the pushed commit.
