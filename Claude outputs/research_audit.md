# Research audit: every proposal promise, checked

Done by Claude for Tapas, 2026-11-21: proposal v4 checked line by line
against the code and the results.

Legend: ✅ done · 🔧 gap found and fixed in this audit · ⏳ waits for
Marco or Tapas · ⚠️ done differently than written; explain this in the
report.

## Task and data

| Proposal says | Status | Evidence |
|---|---|---|
| Taxa fixed; place, don't select | ✅ | `capacity.counts_for_total` keeps the taxa |
| Target 500; fill as far as possible with constant proportions | ✅ | Capacity search, largest remainder; max share deviation ≤ 0.44 percentage points |
| 20 cm grid with masks; three areas (plain, path, hole) | ✅ | `geometry.py`, `DECISIONS.md` |
| Lists and masks as separate inputs; every list on every area | ✅ code · ⏳ data | `--list`, `[lists.*]`; only list C exists |
| Data gaps: spacing missing for var. sativum and Epilobium | ✅ sativum (fallback, flagged) · ⏳ Epilobium | Epilobium has no traits at all; pilot excludes it |
| Leaf height missing; soft rules skip taxa without the trait | ✅ | Height rule ignores plants with unknown height |
| No bulbs although the config asks for 3 | ⏳ | Question 11 in the email to Marco |

## Quantities (RQ2)

| Proposal says | Status | Evidence |
|---|---|---|
| Largest-remainder counts for any N | ✅ | `capacity.counts_for_total`, tested |
| Disc-area screen A = Σ π (d/2)² | ✅ | Used as the upper bound of the search |
| Largest N ≤ 500 that greedy places in all seeds; bisection then single steps | ✅ | `experiments.capacity_for_geometry`; N-1 and N+1 checked |
| N then fixed so greedy and SA place the same plants | ✅ | Same counts for both |
| Check the final N and its neighbours (greedy may be non-monotone) | ✅ | Logged; the capacity curve (figure 4) shows the drop |
| Report "deviation from target proportions" | 🔧 | Was recorded but not reported. Now a table in `hypotheses.md` |

## Rule model (RQ1)

| Proposal says | Status | Evidence |
|---|---|---|
| Hard: plantable cell, clearance d/2 via padded distance transform | ✅ | Clearance bug (10 cm too loose) fixed earlier |
| Hard: D_ij ≥ (d_i + d_j)/2; max(d_i, d_j) tested | ✅ | E3 `pair_max` |
| Energy E = Σ w_k E_k, each E_k in [0, 1] | ✅ | `rules.py`, tests |
| Grouping, height, local flowering, structural rules as in table 2 | ✅ | Sociability parsing bug fixed earlier |
| Height: directional variant if a viewing side is given | ⏳ | Question 9 to Marco |
| Global seasonal flowering only reported | 🔧 | Was not reported anywhere. Now in `hypotheses.md` and `season_profile.csv` |
| Colour distribution optional | ✅ (left out) | Reason in `notes/rule_catalogue.md` |
| Every term reported separately | ✅ | `records.csv`, figure 3 |
| Rule catalogue from the literature | ⏳ Tapas | Draft in `notes/rule_catalogue.md`; sources must be read |

## Algorithm

| Proposal says | Status | Evidence |
|---|---|---|
| Greedy order: fewest feasible cells, largest spacing, most restrictive grouping | ✅ | `greedy.insertion_order` |
| …with functional category as a secondary criterion | 🔧 | **Was missing.** Now structural plants, then companions, then ground cover. Tested; all results rerun |
| Random tie-breaking by seed | ✅ | |
| Lowest-energy admissible cell; infeasible if none | ✅ | |
| SA moves: shift (nearby), swap (spacing rechecked), group move | ✅ | Swap and group bugs fixed earlier |
| Acceptance min(1, exp(−ΔE/T)), geometric cooling | ✅ | |
| Upstream T0 = 10, cooling 0.9995, 20,000 iterations as starting points, tuned on pilots | ⚠️ | T0 = 10 never improved; T0 now automatic (acceptance 0.05), tuned on seeds 100-105. Explain in the report |
| Incremental ΔE with a spatial lookup | ⚠️ | Incremental and exact (tested), but by vectorized distance to all plants, not a grid lookup. Fast enough (0.1-0.3 s per greedy run) |
| Best plan retained | ✅ | |

## Experiments and evaluation (RQ3)

| Proposal says | Status | Evidence |
|---|---|---|
| Python, NumPy, SciPy; configuration-driven; seeds recorded | ✅ | `config/example_C.toml`, copied into each results folder |
| Reproducibility | 🔧 | Package versions were not saved. Now `versions.txt` in each results folder |
| 20 seeds on every area (and list) | ✅ (list C) | |
| E1 insertion order (H3) | ✅ | H3 split into failures (H3a) and energy (H3b) |
| E2 greedy vs. greedy + SA paired by seed (H1, H2) | ✅ | At capacity N and at 97 plants |
| E3: pair rule, weights, grid, spacing fallbacks | ✅ | Plus upper spacing, soft spacing, exclusion, no-grouping |
| Budget check: restarts with the same number of energy evaluations | ⚠️ | Matched by **time** instead: one greedy run already scores more candidates than 20,000 SA steps, so an equal evaluation count allows no restart at all. Explain in the report |
| Metrics: total energy and terms | ✅ | |
| Metric: hard violations (must be 0) | ✅ | 0 in all runs |
| Metric: share of infeasible runs, number of plants placed | ✅ | E1 table, `records.csv` |
| Metric: monthly flowering coverage | ✅ | `monthly_coverage.csv`, figure 5 |
| Metric: runtime | 🔧 | Was recorded but not reported. Now a table in `hypotheses.md` |
| Median, IQR, one-sided paired Wilcoxon per area, Holm | ✅ | |
| H1: "gain expected to be larger on the path and hole areas" | 🔧 | **Was never tested.** Now a one-sided Mann-Whitney test per area pair with Holm, plus Kruskal-Wallis |
| Effect sizes (not promised, but examiners ask) | 🔧 | Rank-biserial r added to the E1, E2 and restart tables |
| Conclusions limited to the three scenarios | ✅ | Limitations section |
| Maps coloured by bloom month and scaled by height, reviewed with the supervisor | ✅ maps · ⏳ review | Run maps, figures 1-5, plan viewer |
| Limitations: rules, traits, weights; few structural plants; fixed plant count | ✅ | `notes/research_answers.md` |

## Not in the proposal, but found and worth reporting

- Two rules don't vary with list C: structural spread is always 0 and
  height is about 0.005. Report this as an RQ1 finding.
- The structural rule can never be violated while spacing is hard. A
  redesign is suggested (question 10 to Marco).
- 500 plants fit only if spacing is soft, and then 98 % of plants are
  closer than recommended (E3 `spacing_soft`).

## What the audit changed

1. Greedy order now uses the functional category as a secondary criterion
   (`src/greedy.py`, `src/rules.py`). This changes the greedy plans, so
   **all results were rerun** (`results/baseline`, `results/e3_*`).
2. New analyses in `src/analysis.py`, written to every `hypotheses.md`:
   - the area comparison for H1;
   - effect sizes;
   - a runtime table;
   - a table of deviation from the target proportions;
   - the season-wide flowering profile.
3. `versions.txt` saved with every run.
4. Tests added: 43 in total.
5. Two more fixes while checking the new tables:
   - The proportion table first compared each plan with its own scaled
     counts, so it always showed 0. It now compares with Marco's supplied
     list (worst case 0.44 percentage points in the baseline).
   - `python -m src.reanalyze <folders>` rebuilds every table from the
     saved files, without rerunning.

## Conclusions that changed (important for the report)

All runs were redone with the corrected greedy order: 1,860 runs, 0 hard
violations.

| Before the audit | After the audit |
|---|---|
| "H1: path and hole gain more, as predicted" (only medians compared) | **Not supported.** Path 6.2 %, hole 5.4 %, rectangle 5.4 %; one-sided Mann-Whitney, Holm p = 0.41; Kruskal-Wallis p = 0.68. With the max pair rule the rectangle even gains the most |
| Budget check: SA and 17 restarts "close" in the baseline (not significant) | **SA wins** at equal time: better in 85 / 70 / 80 % of seeds, Holm p ≤ 0.009, large effect (r = 0.6-0.7). The margin is small (about 0.01 score units). The result is sensitive to the greedy order, so report it with that caveat |
| SA gain about 5 % "because only grouping can move" | SA with 5× the iterations gains about 13 %, better in all 60 seeds (E3 `sa_long`). **The 20,000 iterations from the upstream config are too few.** Tune the SA length before the final runs |
| E2 at 97 plants: 85-100 % of runs improve | 100 % of runs improve, median 7.6-8.1 % |

Unchanged:
- capacity (153 / 137 / 137);
- H2 (100 % of runs improve);
- H3a supported, H3b not supported;
- all E3 patterns: stricter spacing or balanced weights give SA gains of 17-33 %, and soft spacing fits 500 / 433 / 465 plants with 98 % of plants closer than recommended.

## Next steps from the audit

1. **Tune the SA length:** pick the number of iterations where the
   energy curve flattens, and add that to the config before the final runs.
2. Rewrite H1 in the report: part 1 (positive gain) supported, part 2
   (larger on path and hole) not supported.
3. Report the budget check with its sensitivity to the greedy order.
