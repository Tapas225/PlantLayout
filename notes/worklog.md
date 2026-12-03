# Work log: what was changed, where, and why

Written by Claude for Tapas, 2026-11-19. Every change is also listed in
`DECISIONS.md` with its reason. This file is the "where to look" map.

How to check that everything works:

    python -m pytest -q          # 41 tests, all must pass
    python -m src.run --quick    # about 30 s, writes results/<timestamp>/

---

## Session 1: fixes and speed (00:50-01:10)

| What | Where | Why |
|---|---|---|
| Grouping rule never worked: the pattern looked for "Stufe 1/2/3", but the data says "Stufe I/II/III" | `src/rules.py`: `SOCIAL_PATTERN`, `sociability_intervals()` | Grouping penalty was always 0 |
| Flowering penalty divided by 12 months | `src/rules.py`: `local_flowering_penalty()`, `RuleContext.build()` (season) | The proposal says season months; the list blooms April-October |
| Flowering blocks moved with the plants | `src/rules.py`: `RuleContext.block_cells` | The proposal says the *area* is divided into blocks |
| Structural plants were never loaded | `src/plant_data.py`: `load_report_functional_types()`, `structural_taxa()` | The structural rule was always 0 |
| Plants could stick out 10 cm past the bed edge | `src/geometry.py`: `build_geometry()` (minus half a cell) | The edge distance was measured to the padding cell centre |
| SA swap built every pair every step; group move shifted the whole taxon | `src/annealing.py`: `_apply_random_move()` | Slow, and not what the proposal describes |
| Fast, exact energy | `src/state.py` (new): `LayoutState`, `candidate_energies()` | Greedy took more than 4 min for 97 plants; now 0.14 s |
| Rule context (traits, season, blocks) | `src/rules.py`: `RuleContext`, `TaxonTraits` | One place for every value the rules need |
| SA starting temperature set automatically | `src/annealing.py`: `estimate_initial_temperature()` | T0 = 10 never improved anything |
| Command-line runner | `src/run.py` (new) | One command from data to results |
| Statistics | `src/analysis.py` (new) | Wilcoxon, Holm, H1-H3 tables |
| Figures | `src/plots.py` (new) | Maps, improvement chart, SA trace |
| Exactness tests | `tests/test_state.py` (new) | Fast energy = slow full energy |

## Session 2: experiments (01:15-02:00)

| What | Where | Why |
|---|---|---|
| Hard-violation count in every result row | `src/experiments.py`: `hard_violations` field | Proposal metric "must be zero" |
| Restart baseline (budget check) | `src/experiments.py`: `run_experiments(restarts=...)`; config `[experiments] restarts` | Proposal: is SA better than more greedy runs? |
| H3 in two parts + exact McNemar test | `src/analysis.py`: `mcnemar_exact()`, `hypothesis_tables()` | Random order fails too often to compare energies at capacity |
| Layout stability | `src/experiments.py`: `layout_distance()`, `layout_stability()` | Cheap extra from the plan: do seeds give similar plans? |
| Max pair rule | `src/rules.py`: `pair_minimum()`; `src/state.py` | E3 alternative from the proposal |
| Upper planting distance | `src/capacity.py`: `spacing_map(trait=...)` | E3 alternative |
| E3 variants | config `[variants.*]`; `python -m src.run --variant <name>` | One switch per modeling choice |
| E3 summary table | `src/e3_summary.py` (new) | Collects all variants into one table |
| Rule catalogue draft | `notes/rule_catalogue.md` | RQ1; sources still to be read by Tapas |

## Session 3: open proposal items (02:10-)

| What | Where | Why |
|---|---|---|
| Spacing as a soft rule | `src/rules.py`: `spacing_penalty()`, `RuleContext.hard_spacing_factor`, `RuleWeights.spacing`; `src/state.py`: `_shortfalls()`, `sp`; config `[variants.spacing_soft]` | Proposal E3 alternative "spacing as soft preference" |
| E2 at the supplied list size (97 plants) | `src/run.py`: `supplied_N` experiment now includes SA | Proposal alternative "quantities of the supplied list" |
| Monthly flowering coverage | `src/experiments.py`: `monthly_coverage()`; `src/run.py`: `monthly_coverage.csv`; `src/plots.py`: `monthly_coverage_chart()` | Proposal metric "monthly flowering coverage" |
| Several plant lists | config `[lists.*]`; `python -m src.run --list <name>`; `plant_list` column in records | Proposal: "every supplied list on every area" |
| Tests for all of the above | `tests/test_extensions.py` | Same standard as the rest |

### How the soft spacing rule works (E3 variant `spacing_soft`)

- The hard floor is now half the recommended distance:
  D_ij >= 0.5 · (d_i + d_j)/2. Below that, plants physically overlap.
- Between the floor and the recommended distance, each pair gets a
  shortfall of 1 - D_ij / r_ij.
- Each plant sums its shortfalls x_i, and its score is x_i / (1 + x_i).
  That score lies between 0 and 1 and never hits a ceiling.
- The penalty is the mean score, weight 1 in this variant and 0 in the
  baseline.
- A first version used min(1, mean sum). At 500 plants it was always
  1.0, so SA got no signal. It was replaced before the full run.

### How to add another plant list (when Marco sends A and B)

1. Copy `Plant_traits_list_A.csv` and the report into `data/raw/`.
2. Add to `config/example_C.toml`:

       [lists.A]
       traits_csv = "data/raw/Plant_traits_list_A.csv"
       optimization_report = "data/raw/optimization_report_A.txt"

3. Run `python -m src.run --list A --out results/list_A`.
4. If a taxon has no planting distance, the run stops and names it. Add a
   fallback under `[spacing_fallbacks_cm]`, or exclude the taxon under
   `[pilot]`, and write the reason in `DECISIONS.md`.

## Session 4: visualizations (2026-11-20)

| What | Where | Why |
|---|---|---|
| Six report figures | `src/report_figures.py` → `results/report_figures/` | Show how the method works, not only the numbers |
| Before/after map with arrows and swap rings | `fig1_before_after()` | RQ3: what SA actually changes |
| Group map: right / close / far off | `fig2_groups()` | A first version said "more groups right", but the count stayed at 27; the gain comes from far-off groups becoming close (25 → 17). Changed to three levels so the title is true. |
| Score split by rule | `fig3_energy_breakdown()` | Uses means, so the parts add up exactly to the total (medians did not) |
| Capacity curve | `fig4_capacity_curve()`, cached in `capacity_curve.csv` | RQ2: where N = 153 comes from, rules vs. pure packing |
| Flowering by month | `fig5_flowering()` | RQ1: the April/October gap is set by the plant list |
| SA vs. restarts per setting | `fig6_sa_vs_restarts()` | RQ3/E3: when SA beats simple restarts |
| Interactive plan viewer | `src/make_viewer.py`, `src/viewer_template.html` → `results/plan_viewer.html` | For the map review with Marco; also published as a private claude.ai page |

## Session 5: audit and new algorithm (2026-11-21)

| What | Where | Why |
|---|---|---|
| Line-by-line audit of the proposal | `notes/research_audit.md` | Make sure no promise is missed |
| Functional category as the secondary greedy criterion | `src/greedy.py` (`insertion_order`), `src/rules.py` (`functional_rank`) | It was in the proposal but missing from the code |
| H1 part 2 test, effect sizes, runtime, proportions vs. the supplied list, season profile | `src/analysis.py`, `src/reanalyze.py` | Promised or expected, but not reported |
| Rebuild tables without rerunning | `python -m src.reanalyze <folders>` | Fix or extend the analysis of finished runs |
| Package versions per run | `versions.txt` in each results folder | Reproducibility |
| Full rerun of the baseline and all E3 variants | `results/` | Required after the greedy order change |
| SA length check | config `[variants.sa_long]` | SA with 5× the iterations: gain 5 % → 13 % |
| New algorithm definition | `notes/new_algorithm.md` | LNS with growth; the reason for it was revised after the SA check |
| Corrected figure 6 title | `src/report_figures.py` | The old title ("close") was no longer true |

## Session 6: new algorithm built (2026-11-21)

| What | Where | Why |
|---|---|---|
| LNS with growth | `src/lns.py` | New method, defined in `notes/new_algorithm.md` |
| Exact plant removal and undo | `src/state.py`: `remove()`, `save()`, `restore()` | Needed for destroy and repair, and for rejecting a rebuild |
| Yes/no switch | config `[lns] enabled`; `src/run.py`, `src/experiments.py` | LNS can join the main pipeline later with one setting |
| Separate experiment E4 | `src/lns_experiment.py` → `results/e4_lns`, `results/e4_lns_x5` | H4 (LNS vs. SA) and H5 (growth) |
| Tests | `tests/test_lns.py`, `tests/test_state_remove.py`, `tests/test_config.py` | Exactness, feasibility, reproducibility, switch, config |
| Bug: a broken config line after an edit | `config/example_C.toml` | Found by the first E4 run; a config test now catches it |
| Usage, checks and results | `notes/lns.md` | |

---

## Session 7: other data and other computers (2026-11-21)

| What | Where | Why |
|---|---|---|
| Plant list from a simple CSV | `src/plant_data.py`: `load_counts_csv`, `PlantList`, `load_plant_list` | Other lists without the optimizer report |
| Beds from 0/1 mask files | `src/geometry.py`: `read_mask_csv`, `resolve_geometry`, `geometry_from_mask` | Any bed shape |
| Each run saves its inputs and beds | `run_inputs.json`, `masks/` (in `src/run.py`) | Later steps rebuild the exact same model |
| One loader for finished runs | `src/reanalyze.py`: `load_run`, `RunSettings` | Figures, LNS and viewer use the same settings as the run |
| Bug: figures/viewer used list C after `--list A` | `report_figures.py`, `make_viewer.py`, `lns_experiment.py` | Now read from the run |
| Bug: figure titles had list C results written in | `report_figures.py` | Now computed from the run |
| Bug: figure 6 mixed in list C runs | `report_figures.py` (`--compare`) | Only runs with the same plant list |
| Figures follow the bed shape | `pair_figure`, fig5 layout | Square and long beds |
| Warning: plant too wide for a bed | `geometry.taxa_that_cannot_fit`, `run.py` | Found with the strip test bed |
| Example with other data | `config/example_other.toml`, `data/example_other/` | Template for new data |
| Tests | `tests/test_universal.py` (8 tests, 62 in total) | Other list, odd beds, full chain |
| Fresh-computer test | Python 3.11, clean venv | Passed with newest and oldest packages, same numbers |
| Requirements | `requirements.txt` (lower bounds), `requirements-tested.txt` | Install on any computer |
| Guide | `notes/using_other_data.md`, `RUN_LOCALLY.md` 1.5 and 8 | |

---

## Session 8: promises from the earlier proposal (2026-11-21)

| What | Where | Why |
|---|---|---|
| Bootstrap 95 % CI of the median | `src/analysis.py`: `bootstrap_median_ci`; `hypotheses.md`, `e4.md` | Promised in the proposal, was missing |
| SA length pilot | `src/sa_length_pilot.py` → `results/pilot_sa_length/` | "Tuned using pilot runs" |
| Proposal vs. results, and the graphics papers | `notes/proposal_vs_results.md` | What to change in the report text |
| Share of plants on fallback distances | `analysis.fallback_share`; `hypotheses.md`, `fallback_share.csv` | Promised in the proposal, was missing |
| Viewer height colours follow the plant list | `src/viewer_template.html` | Were fixed to 10–120 cm (list C is 15–80 cm) |
| E5: practice and VARPOD-style starts vs. greedy | `src/baselines.py`, `src/baseline_experiment.py` → `results/e5_baselines/`, `notes/e5_baselines.md` | Is the method better than practice and a published method? |
| Tests | `tests/test_universal.py`, `tests/test_baselines.py` (68 tests in total) | |

---

## Session 9: after reading the papers (2026-11-29/30)

| What | Where | Why |
|---|---|---|
| Spacing tolerance variant | `config/example_C.toml` `[variants.spacing_tolerance]` → `results/e3_spacing_tolerance/` | Tapas: allow 55 cm for 60 cm with a penalty |
| Spread rule (5th soft rule) | `src/rules.py` `spread_penalty`, `block_areas`; `src/state.py`; `[variants.spread]` → `results/e3_spread/` | Tapas: plants over the whole bed |
| Alternative plans (seeds / MCMC) | `src/alternatives.py` → `results/alternatives/` | Merrell et al.: several good plans |
| E6 constraint programming | `src/cp_models.py`, `src/cp_experiment.py` → `results/e6_cp/` | Adamo et al.: CP models, scaling, true capacity |
| Optional requirement | `requirements-optional.txt` (ortools) | CP only |
| Tests | `tests/test_universal.py` (spread), `tests/test_cp_and_alternatives.py` (72 in total) | |
| Note | `notes/e6_and_extensions.md` | Results and meaning |
| Self-check | `src/selfcheck.py`; RUN_LOCALLY section 3 | One command checks Python, packages, tests and every tool; tested on a fresh Python 3.11 with and without OR-Tools |
| Viewer "Compare" switch | `src/make_viewer.py`, `src/viewer_template.html`; `--cp` | See alternative plans and CP plans side by side |

---

## Results folders

| Folder | What it is |
|---|---|
| `results/baseline` | Main run: capacity, E1, E2 at capacity N and at 97 plants, restarts, stability, monthly coverage |
| `results/e3_pair_max` | Pair rule max(d_i, d_j) |
| `results/e3_spacing_upper` | Upper planting distance |
| `results/e3_spacing_soft` | Spacing as a soft rule |
| `results/e3_grid_10cm` | 10 cm grid |
| `results/e3_fallback_60` | Chicory fallback 60 cm |
| `results/e3_exclude_sativum` | Chicory excluded |
| `results/e3_weights_normalized` | Scale-normalized weights |
| `results/e3_no_grouping` | Grouping weight 0 |
| `results/e3_*_restarts*` | The same settings plus the restart baseline |
| `results/e3_summary.csv` | All E3 variants in one table |
| `results/report_figures` | The six report figures (session 4) |
| `results/plan_viewer.html` | Interactive viewer, open in a browser |
| `results/_old_to_delete` | Old pilot before the fixes: safe to delete |

## Still open (not code)

- Marco: Epilobium traits, capacity definition, pair rule, weights,
  viewing side or zones, further lists.
- Tapas: read the sources in `notes/rule_catalogue.md`, then cite.
- Tapas: commit and push (GitHub is not linked to Claude).
