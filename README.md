# PlantLayout

Reproducible implementation of the research project *Rule-Based Optimization
of Perennial Planting Plans by Greedy Insertion and Simulated Annealing*.

## Project layout

- `config/`: configuration files and experiment settings
- `data/raw/`: source inputs copied unchanged from the supplied files
- `notes/`: research notes and rule definitions
- `results/`: generated outputs; keep source data separate from results
- `src/`: implementation
- `tests/`: focused automated tests

The initial inputs are example list C:

- `data/raw/Plant_traits_list_C.csv`
- `data/raw/optimization_report_C.txt`

The source files are retained in long-format/report form. Data
normalization belongs to Step 1 and must preserve duplicate trait intervals.

The Step 1 loader is in `src/plant_data.py`. It validates the CSV schema,
retains all source rows, reads quantities from the report's detailed plant
list, and does not silently fill missing numeric traits.

The Step 2 geometry implementation is in `src/geometry.py`. It creates the
rectangle, path, and hole masks on the 20 cm grid and computes padded
Euclidean boundary clearance maps for hard edge constraints.

The Step 3 count utilities are in `src/capacity.py`. They implement
largest-remainder allocation, the proposal's necessary disc-area screen, and
a bounded capacity-search helper. The area screen intentionally rejects
missing spacing values until a documented fallback is supplied.

The Step 4 rule model is in `src/rules.py`. It exposes hard-constraint
violations and separate penalties for grouping, height structure, local
flowering coverage, and structural-plant spacing.

The Step 5 constructor is in `src/greedy.py`. It supports both
most-constrained-first insertion and the matched random-order baseline, and
records energy evaluations and failed placements.

The Step 6 annealer is in `src/annealing.py`: shift, swap and cluster
group moves, automatic initial temperature, best-so-far retained.

Fast, exact scoring is in `src/state.py` (`LayoutState`). `src/rules.py`
is the slow full reference; `tests/test_state.py` checks that both agree.

The Step 7 runner is `src/run.py`, with experiments in
`src/experiments.py`, statistics in `src/analysis.py` (one-sided paired
Wilcoxon tests, Holm correction) and figures in `src/plots.py`.

## Running

Step-by-step guide for your Mac: see `RUN_LOCALLY.md`.

Requires Python 3.11+ with numpy, scipy, pandas, matplotlib, tabulate and
pytest:

    pip install -r requirements.txt   # Python 3.11+; see RUN_LOCALLY.md 1.5
    python -m pytest -q            # all tests
    python -m src.selfcheck        # tests + every tool once (about 4 min)
    python -m src.run --quick      # 3 seeds, short SA, about 20 s
    python -m src.run              # full run from config/example_C.toml

Another plant list: add a `[lists.<name>]` block to the config, then
`python -m src.run --list <name>`. Your own plant list (simple CSV) or
your own bed shapes (0/1 mask files): `notes/using_other_data.md`, with
the working example `config/example_other.toml`. `notes/worklog.md` says step by step
how, and lists every change made to the code and why.

To rebuild all tables of finished runs without rerunning:
`python -m src.reanalyze results/baseline results/e3_*`.

New algorithm (LNS with growth, separate, off by default):
`python -m src.lns_experiment`; see `notes/lns.md`.

E3 sensitivity variants are defined in `[variants.*]` of the config:

    python -m src.run --variant pair_max --out results/e3_pair_max
    python -m src.e3_summary results/baseline results/e3_*

A run writes to `results/<timestamp>/`: `capacity.csv`, `plant_counts.csv`,
`records.csv` (one row per area, seed and method, with every energy term),
`hypotheses.md` (H1-H3 tables, restart budget check, layout stability,
hard-violation count), `stability.csv`, `layouts/*.csv` and `figures/*.png`.

Epilobium angustifolium 'Album' is excluded by the `[pilot]` block in the
configuration until its traits are confirmed (see `DECISIONS.md`).

## Configuration

The configuration is in `config/example_C.toml`. Paths are relative to
the repository root, so runs do not depend on the current working
directory.
