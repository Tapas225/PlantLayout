# LNS with growth: how to use it, how it was checked, results

Written by Claude for Tapas, 2026-11-21. The design and motivation are in
`notes/new_algorithm.md`; this note covers the built version.

## 1. What was built

| File | What it does |
|---|---|
| `src/lns.py` | The algorithm: `large_neighbourhood_search()` with 4 destroy operators (window, worst group, random, species patch), greedy repair, the SA acceptance rule, and the optional growth step |
| `src/state.py` | Two new tools the algorithm needs: `remove()` (take a plant out) and `save()` / `restore()` (exact undo of a rejected rebuild) |
| `src/lns_experiment.py` | The separate experiment E4: greedy, SA, LNS and LNS with growth from the same greedy start |
| `src/experiments.py`, `src/run.py` | The yes/no switch (see below) |
| `config/example_C.toml`, section `[lns]` | All settings, with `enabled = false` |
| `tests/test_lns.py`, `tests/test_state_remove.py`, `tests/test_config.py` | 12 new tests (54 in total) |

## 2. The yes/no switch

In `config/example_C.toml`:

    [lns]
    enabled = false

- **`false` (now):** the main pipeline (`python -m src.run`) works exactly
  as before. A test checks this: switching it off gives the same results
  as without LNS.
- **`true` (later, if Marco agrees):** every main run also adds
  `greedy_lns` (and `greedy_lns_growth` if `growth = true`) as extra
  methods. They appear in `records.csv`, `hypotheses.md` and the viewer
  data, from the same greedy start as SA.

Nothing else needs to change.

## 3. Running the separate experiment (E4)

    python -m src.lns_experiment                         # 20 seeds, about 10 min
    python -m src.lns_experiment --seeds 3               # quick check
    python -m src.lns_experiment --scale 5 --out results/e4_lns_x5   # both methods 5× longer

It reads the capacity N per bed from `results/baseline`, so run the
baseline first. The output in `results/e4_lns/` is:

- `e4.md`: the tables for H4 and H5;
- `records.csv` and `layouts/`;
- `proportions.csv`;
- `figures/map_<bed>_seed0.png`: greedy | SA | LNS | LNS with growth.

## 4. How it was checked (bugs looked for)

| Check | Result |
|---|---|
| `remove()` + `add()` in random order, 60 steps, normal and soft spacing: fast energy vs. full recalculation | Equal (to 10⁻⁹) |
| `save()` / `restore()` after 10 removals and an addition | Plan and energy restored exactly |
| LNS result: energy vs. full recalculation | Equal |
| LNS never ends worse than its start | Yes (best plan kept) |
| Without growth: the same plants (species and counts) as the start | Yes |
| With growth: counts = largest remainder for the new N | Yes, exactly |
| Hard constraints: baseline, max pair rule, soft spacing | 0 violations in every test and in all 240 E4 runs |
| Same seed → same plan | Yes |
| Growth without the supplied list | Refused with a clear error |
| Switch off → main results unchanged | Yes (test) |
| Config file parses and all sections are valid | New test (`test_config.py`). It was added after a real bug: an edit had broken a comment line in the config, and no earlier test read the config |

Bugs found and fixed while building it:
1. The broken config line above.
2. Removal order: plants must be removed from the highest index down,
   because `remove()` moves the last plant into the freed slot. Removing
   in a different order would remove the wrong plants. This is handled in
   `_remove_indices()` and covered by the tests.

## 5. Results (E4, list C pilot, 20 seeds per bed)

Settings:
- SA: 20,000 iterations.
- LNS: 200 rebuilds, which takes about the same time.
- Growth: every 5th rebuild.

**H4: LNS vs. SA, same plants, about the same time: supported.**

| Bed | SA gain | LNS gain | LNS better | p (Holm) | Time SA / LNS |
|---|---|---|---|---|---|
| Rectangle | 5.4 % | 16.8 % | 100 % of seeds | < 0.001 | 2.6 s / 3.0 s |
| Path | 6.2 % | 16.3 % | 100 % | < 0.001 | 2.5 s / 2.3 s |
| Hole | 5.4 % | 16.9 % | 100 % | < 0.001 | 2.5 s / 2.4 s |

LNS mainly improves grouping (rectangle seed 0: 0.090 with SA, 0.064 with
LNS). It rebuilds whole groups at once, which SA's one-plant moves cannot
do. With 200 rebuilds LNS also does better than SA with 5× the time (E3
`sa_long`, same greedy starts: about 13 %).

**H5: growth beyond the greedy capacity: supported.**

| Bed | Greedy capacity | LNS with growth (median, range) | Gain | Worst proportion error |
|---|---|---|---|---|
| Rectangle | 153 | 165.5 (159-168) | +8.2 % | 0.45 pp |
| Path | 137 | 147 (142-153) | +7.3 % | 0.37 pp |
| Hole | 137 | 150.5 (142-153) | +9.9 % | 0.45 pp |

Every seed grew. All plans keep the full planting distances (hard
constraints), so this is real extra capacity, not denser planting.

**Same comparison with 5× the budget for both** (`results/e4_lns_x5`:
SA 100,000 iterations, LNS 1,000 rebuilds):

| Bed | SA gain | LNS gain | LNS better | Time SA / LNS | Growth: capacity → median N (range) |
|---|---|---|---|---|---|
| Rectangle | 12.9 % | 25.0 % | 100 % | 11.9 s / 13.4 s | 153 → 173 (166-180), +13 % |
| Path | 12.8 % | 23.8 % | 100 % | 11.7 s / 11.1 s | 137 → 153 (148-159), +12 % |
| Hole | 11.4 % | 22.9 % | 100 % | 11.9 s / 10.9 s | 137 → 159 (148-159), +16 % |

All 240 runs have 0 violations, and the proportions stay within 0.52 pp.
SA's numbers here equal those of the E3 `sa_long` check, which confirms
the setup.

**Conclusion:** LNS beats SA at both budgets, in every seed, and
roughly doubles SA's gain. On the path and hole beds LNS even used less
time than SA, so the small extra time on the rectangle does not explain
the result. Growth gets more plants with more time (+8 % at the normal
budget, +12-16 % at 5×).

## 6. Limits and fairness notes

- **Time:** on the rectangle, LNS used 12-18 % more time than SA. On the
  path and hole beds it used less and still won by the same margin, so
  this does not explain the result.
- **Scores with growth:** a plan with more plants has a different score
  scale (the rules are averages), so H4 compares only plans with the same
  number of plants. H5 is judged by plant count, violations and
  proportions.
- **Tuning:** the LNS settings (window 1.5 m, 5-15 % destroyed, 200
  rebuilds) are first choices, not tuned. Tuning them, on separate seeds,
  would be the next step if Marco wants LNS in the project.
- **Literature:** read the LNS sources in `notes/new_algorithm.md` before
  citing anything.
