# Decisions and unresolved assumptions

## Initial decisions

- Example list C is the first development dataset.
- Source inputs are kept unchanged under `data/raw/`.
- The grid cell size is 0.2 m by 0.2 m.
- The target is 500 plants, subject to the capacity search.
- Experiment seeds are fixed and recorded in configuration.
- Input paths are repository-relative.
- The long-format trait table remains the source of truth; repeated values
  are preserved rather than deduplicated.
- Missing planting distances remain missing until the documented fallback is
  selected.
- The initial geometry benchmark uses a 5 m by 10 m outer bounding box
  (1,250 cells), with a 0.4 m vertical path or a centred 2 m by 2 m hole.
- Path and hole geometries retain the rectangle's outer bounding box; only
  plantable-cell count changes.
- Boundary clearance uses a one-cell non-plantable padding before the
  Euclidean distance transform.

## Step 1 data validation

- The CSV contains 17 taxa and 1,006 trait rows.
- The detailed report plant list contains 17 taxa and 100 plants.
- Missing lower planting distance values occur for `Cichorium intybus var.
  sativum` and `Epilobium angustifolium 'Album'`.
- Multiple sociability intervals occur for `Ajuga reptans 'Stölzle'`,
  `Centaurea jacea 'Caramia' - R -`, and `Hieracium bornmuelleri`; all
  intervals are retained.
- Relative quantities for a requested total use largest-remainder allocation;
  ties are resolved deterministically by taxon name.
- The disc-area screen interprets CSV planting distances as centimetres and
  converts them to metres.
- Capacity search uses bisection under an explicit monotonic-feasibility
  assumption and verifies the counts immediately below and above the result.
- Rule penalties are returned separately and remain in the interval [0, 1];
  weights are applied through `EnergyBreakdown.weighted()`.
- Sociability entries are interpreted as the union of all intervals recorded
  for a taxon, not as a single deduplicated value.
- Greedy tie-breaking uses the run seed; candidate energy evaluations are
  counted individually for later budget matching.
- Annealing currently uses exact full-energy recomputation for correctness;
  `energy_delta()` is the verification reference before introducing a
  spatially incremental evaluator.
- Experiment records use one row per geometry, seed, and method so paired
  comparisons remain reproducible and can be exported without recomputation.
- Confirmed fallback: `Cichorium intybus var. sativum` uses 50 cm from
  `Cichorium intybus var. intybus`.
- Unresolved: `Epilobium angustifolium 'Album'` requires supervisor
  confirmation and is not assigned a fallback.
- Interim pilot choice: exclude `Epilobium angustifolium 'Album'` explicitly,
  reducing the pilot list from 100 to 97 plants; this is not the final
  research dataset.
- A bounded 8-plant smoke test completed on all three geometries. The
  97-plant pilot was stopped after exceeding four minutes because full
  energy recomputation makes greedy candidate evaluation expensive; the
  spatially incremental evaluator is therefore required before large runs.
- The evaluator abstraction was added without changing scores. Local cached
  rule terms remain the next performance task.
- Profiling showed trait parsing was a measurable repeated cost; identity
  caches were added for sociability, height, and bloom-month features. The
  larger local-neighbourhood cache is still pending.
- Hard-constraint checks were vectorized after profiling; the bounded
  8-plant profile improved from about 3.0 s to 2.5 s with unchanged tests.
- Height neighborhoods now use one distance matrix per candidate instead of
  recomputing distances for every plant; the bounded profile remains about
  2.4 s with unchanged scores.

## Review and fixes, 2026-11-19

Bugs found in the earlier implementation (each fixed and covered by a test):

- Sociability was never parsed. The pattern looked for the digits 1/2/3,
  but the CSV uses Roman numerals ("Stufe II ..."), so the grouping
  penalty was always 0. Fixed in `rules.SOCIAL_PATTERN`.
- Local flowering divided by 12 months. The proposal defines the share of
  *season* months. The season is now the union of the bloom months of the
  listed taxa (list C: April-October, 7 months). Before, the term could
  never go below about 0.42, which distorted the equal weights.
- Flowering blocks were laid over the bounding box of the current plants,
  so the blocks moved with the plants. Blocks are now a fixed square tiling
  of the area. Block side = sqrt(plantable area * 10 / N), so a block holds
  about ten plants on average.
- Structural plants were never loaded. The functional types are now read
  from the report (`plant_data.structural_taxa`): Centaurea jacea,
  C. jacea 'Caramia', Cichorium intybus var. intybus, Hieracium umbellatum.
- Edge clearance was measured to the centre of the padding cell, half a
  cell beyond the real bed edge, so plants could protrude 0.1 m. The
  clearance map now subtracts half a cell (edge cell centre = 0.1 m).
- The SA swap move built every pair of plants on every iteration, and the
  group move shifted all plants of a taxon. Swap now samples two plants of
  different taxa; group moves one same-taxon cluster by up to 2 cells.

Implementation decisions:

- All distances use integer cell coordinates, so thresholds are exact.
  Positions off the grid count as hard violations.
- A single plant of a taxon with a known sociability level is a cluster of
  size 1 and is scored (before, taxa with one plant were skipped).
- Fast evaluation: `state.LayoutState` keeps per-plant height sums,
  per-block month counts, per-taxon clusters and the structural value, and
  greedy scores all candidate cells in one vectorized step. Its energies
  equal the full reference in `rules.py` (tests in `tests/test_state.py`).
  Greedy for 97 plants: >4 min before, 0.14 s now.
- Greedy order keeps all plants of a taxon together; ties between taxa
  are broken by one random key per taxon and seed.
- Random-order greedy (E1) continues after a plant cannot be placed and
  counts the failed placements (H3). Constrained greedy stops at the first
  failure (capacity definition).
- Capacity search: the disc-area screen gives the upper bound, then
  bisection, then the neighbours N-1 and N+1 are checked. A capacity N
  must succeed in all 20 capacity seeds.

SA temperature (pilot tuning):

- With the upstream values (T0 = 10, cooling 0.9995) SA never improved on
  greedy: energies are about 0.3 and dE about 0.001-0.01, so T0 = 10
  accepts everything and the search never returns below the greedy start.
- T0 is now set automatically: 200 random moves are sampled at the start
  and T0 is chosen so an average uphill move is accepted with probability
  0.05. Cooling is geometric to 0.001 * T0 over the 20,000 iterations.
- Tuning was done on the path area, N = 130, seeds 100-105 (separate from
  the experiment seeds 0-19). Median improvement by initial acceptance:
  0.2 -> 3.7 %, 0.1 -> 5.6 %, 0.05 -> 6.3 %, 0.02 -> 6.6 %.

Findings for the supervisor:

- Epilobium angustifolium 'Album' has no traits at all in the CSV (no
  spacing, height, bloom months or sociability), not only missing spacing.
  It stays excluded from the labeled pilot until confirmed.
- Capacity: the rule-driven greedy places about 150 plants on the
  rectangle and about 137 on the path and hole areas. A pure packing
  greedy (bottom-left, rules ignored) places about 230 / 210 / 200.
  The target of 500 is out of reach at the lower planting distances either
  way, and the rule-driven greedy loses about 30 % of the possible plants.
- With equal weights, structural plants (always 0) and height structure
  (about 0.005) barely vary; local flowering (about 0.22) has a floor set
  by the data (few April / October bloomers); grouping is the main term
  SA can change. Term normalization is a candidate for E3.

## Experiment extensions, 2026-11-19

- Hard violations are counted for every recorded plan (`hard_violations`
  in records.csv). All 1,740 runs so far have 0.
- Restart baseline (budget check): best of K constrained greedy runs with
  seeds `seed * 1000 + k`. K = 17 matches SA's wall-clock time in the
  baseline; with the max pair rule greedy is faster, so K = 34 there.
  Time is used as the budget because one greedy run scores far more
  candidate cells (about 100,000) than SA's 20,000 evaluations, so an
  equal evaluation count would allow less than one restart.
- H3 is tested in two parts: failures at the capacity N (exact one-sided
  McNemar test) and energy at the supplied list size N = 97, where both
  orders succeed (one-sided paired Wilcoxon). Holm across areas.
- Layout stability: mean distance from each plant to the nearest plant of
  the same taxon in another seed's plan, averaged over all seed pairs.
- E3 variants live in `[variants.*]` of the config and run with
  `python -m src.run --variant <name>`; `python -m src.e3_summary` collects
  them. Variants: pair_max, spacing_upper (Pflanzabstand bis, chicory 60
  cm), grid_10cm (SA radii doubled in cells, same in metres), fallback_60,
  exclude_sativum, weights_normalized, no_grouping, and the restart checks.
- Normalized weights = 1 / median term in random-order greedy plans of the
  baseline (grouping 0.111, height 0.0176, flowering 0.265), rescaled to
  grouping = 1: height 6.3, flowering 0.42; structural stays 1.

Main results (pilot, list C without Epilobium, 20 seeds):

- Capacity 153 / 137 / 137 (rectangle / path / hole); pure packing 220 /
  185 / 185; disc screen bound 299 / 277 / 277.
- SA median gain 4.7 / 6.3 / 5.6 %, 100 % of runs improve (H1, H2).
- H3a supported (random order fails in 70-85 % of seeds, constrained in
  0 %); H3b not supported (no energy advantage at N = 97).
- Baseline: SA is not significantly better than 17 restarts with the same
  time. Max pair rule and normalized weights: SA gains 15-30 % and beats
  the restarts in 95-100 % of seeds (p < 0.001).
- 10 cm grid: about 20 % more plants, but SA improves only 60-85 % of runs.
- Results and the written answers to RQ1-RQ3 are in the claude.ai doc
  "PlantLayout: Answers to the Research Questions (Pilot, List C)".

## Open proposal items closed, 2026-11-19 (session 3)

- Spacing as a soft rule (E3 variant `spacing_soft`): the hard pair
  minimum becomes 0.5 x the recommended distance; between that floor and
  the recommended distance each pair has a shortfall 1 - D/r. Each plant
  sums its shortfalls x and scores x / (1 + x); the term is the mean score
  (weight 1 in the variant, 0 in the baseline). Edge clearance stays d/2.
  A first version, min(1, mean of x), saturated at 1.0 with 500 plants
  and gave SA no signal; it was replaced before the full run.
- E2 at the supplied list size: the `supplied_N` experiment (97 plants)
  now runs greedy, random order and SA, matching the proposal alternative
  "quantities of the supplied list".
- Monthly flowering coverage: for each season month, the share of occupied
  blocks with a plant in bloom (`monthly_coverage` in records.csv,
  `monthly_coverage.csv`, figure). It shows why the flowering term has a
  floor: April and October are covered in about 20 % of blocks only.
- Several plant lists: `[lists.<name>]` in the config and
  `python -m src.run --list <name>`; every record carries `plant_list`.
  Only list C exists so far.
- `notes/worklog.md` lists every change with its file and reason.

## Audit, 2026-11-21 (session 5)

Proposal v4 was checked line by line (`notes/research_audit.md`).

- Greedy order now uses the functional category as the proposal's
  secondary criterion: structural plants, then companions, then ground
  cover, then unclassified. It is applied after spacing and sociability,
  before the random tie-break. All results were rerun (1,860 runs, 0
  violations).
- New reported analyses (`src/reanalyze.py`, written to every
  `hypotheses.md`):
  - H1 part 2: one-sided Mann-Whitney per bed pair, Holm, plus Kruskal-Wallis;
  - rank-biserial effect sizes;
  - runtime table;
  - deviation from the *supplied* list's proportions;
  - season-wide flowering profile.
- `versions.txt` (package versions) is saved in every results folder.
- Budget check kept as equal *time*, not equal evaluations: one greedy run
  scores about 100,000 candidate cells, more than 20,000 SA steps, so an
  equal evaluation count would allow no restart at all.
- New E3 variant `sa_long` (100,000 iterations). It more than doubles SA's
  gain, so the upstream 20,000 iterations are too few. The SA length must
  be tuned before the final runs.

Changed conclusions:
- H1 part 2 (larger gain on path and hole) is not supported.
- SA now beats equal-time restarts in the baseline by a small margin.
- See the audit file for the details.

## New algorithm LNS-G, 2026-11-21 (session 6)

- Built as a separate module, `src/lns.py`, with the experiment runner
  `src/lns_experiment.py` (E4). It is NOT part of the main pipeline yet:
  `[lns] enabled = false` in the config. Setting it to `true` adds LNS as
  extra methods to every main run, and nothing else changes. A test checks
  that "off" gives unchanged results.
- LNS settings (first choices, not tuned):
  - 200 rebuilds, which takes about the same time as 20,000 SA steps;
  - window 1.5 m, species patch 2 m, worst group + 1 m;
  - random 5 %, at most 15 % of the plants per rebuild;
  - growth every 5th rebuild;
  - T0 automatic (acceptance 0.05), cooling to 0.001 × T0.
- Growth adds the plant that the largest-remainder rule gives for N + 1.
  If the rounding takes a plant from another taxon, that plant is removed
  first, so the counts always equal the largest-remainder counts.
- Best plan: more plants first, then the lower score. H4 compares only
  plans with the same N.
- E4 pilot results: `notes/lns.md`.

## Other data and other computers, 2026-11-21 (session 7)

- Counts can come from a simple `taxon,count[,functional_type]` CSV
  (`counts_csv`) instead of the optimizer report. English type names
  (structural, companion, ground cover) are accepted next to the German.
- Beds can be given as 0/1 mask files (`[areas.<name>] mask_csv`); first
  line = top edge. Every run saves its exact beds in `masks/` and its
  plant-list inputs in `run_inputs.json`; figures, LNS and the viewer read
  those, not the config.
- Missing traits: a missing height leaves the taxon out of the height
  rule, missing bloom months mean "never flowers", missing sociability
  means no group rule. A missing planting distance still stops the run
  (needs a fallback or an exclusion), because it is a hard rule.
- A plant wider than a bed can never be placed there; the run warns.
  Kept as it is (proportions stay fixed). Question for Marco.
- `requirements.txt` has lower bounds; both ends were tested and give
  identical numbers. `requirements-tested.txt` has the exact versions.

## Bootstrap intervals and SA length pilot, 2026-11-21 (session 8)

- Bootstrap 95 % CI of the median (percentile method, 10,000 resamples,
  seed 12345) added to the H1/H2, restart and E4 tables, as promised in
  the proposal.
- SA length pilot (5 seeds per bed): the gain rises from 7.5/6.0/5.1 %
  at 20,000 to 16.9/16.0/13.5 % at 200,000 iterations and has not
  levelled off. Suggested: 100,000 for the final runs, 200,000 as a
  check. To confirm with Marco.

## E5 baselines, 2026-11-21 (session 8)

- Two comparison starts in a separate pipeline (`src/baselines.py`,
  `src/baseline_experiment.py`): practice (Veitshöchheim random mixing)
  and VARPOD-inspired (score-weighted random cells, biggest first).
  Same hard rules, up to 50 tries, same SA budget for every start.
- Compared at the capacity N (feasibility) and at the supplied list
  (quality), because random placement never fits N.
- Result: greedy start 23–43 % better (all seeds); after 20,000 SA steps
  greedy+SA beats practice+SA in 2 of 3 beds and ties with VARPOD+SA.
  To repeat with the final SA length.

## After reading the papers, 2026-11-30 (session 9)

- Spacing tolerance variant (`hard_spacing_factor = 0.9` + soft spacing):
  capacity 180/162/166 instead of 153/137/137; 19–24 % of plants slightly
  closer than recommended, never below 90 %.
- New soft rule `spread` (total variation distance between plant share and
  area share per block), weight 0 in the baseline. With weight 1: plans
  about 4× more even, grouping about 13 % worse.
- Alternative plans: picking from independent seed runs (default) gives
  plans 4–6× more different than MCMC at fixed temperature, at the same
  quality. MCMC kept as an option.
- E6 constraint programming (OR-Tools, optional dependency): two models
  (grid, interval boxes). Greedy capacity is not the hard-rule maximum
  (CP: about +30 % on full beds; proven maxima up to 6 m²). CP plans score
  about twice as badly on the design rules; CP + SA shows a plants vs.
  design-quality trade-off.

## To confirm before experiments

- Whether the three geometries share one outer bounding box or one plantable
  area.
- Whether the lower planting-distance value is the required minimum in mixed
  plantings.
- Which related taxon supplies each missing spacing fallback.
- Exact interpretation of sociability intervals when a taxon has duplicate
  or disjoint intervals.
- Whether a viewing direction is required for the height rule.
- The weights for the four soft rules.

Every change to these assumptions should be recorded here with its rationale
and the affected experiment.
