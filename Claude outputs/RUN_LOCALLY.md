# How to run PlantLayout on your Mac

Follow the steps in order. Every command goes into the **Terminal** app.
Lines starting with `#` are comments; don't type them.

---

## 0. The big picture: what this program does

Think of a gardener with a list of plants and an empty flower bed.

1. **Read the plant list.** The program reads Marco's CSV (traits:
   planting distance, height, bloom months, sociability) and the report
   (how many of each plant, and which ones are structural plants).
2. **Draw the bed.** The bed is a grid of 20 cm × 20 cm squares. A mask
   says which squares can be planted. The path and the hole are "no".
3. **Decide how many plants fit (RQ2).** The target is 500, which never
   fits. So the program tries smaller numbers until it finds the largest
   number that fits every time, keeping the same mix of species.
4. **Place plants one by one (greedy).** The hardest plants go first:
   large ones, and those with few possible spots. Each plant goes to the
   square that gives the best score at that moment. This is fast, but
   it never goes back to fix an early choice.
5. **Improve the plan (Simulated Annealing, SA).** The program tries
   thousands of small changes: move a plant, swap two plants, or move a
   group. Better changes are kept. Early on, slightly worse changes are
   sometimes kept too, so it can escape a dead end. Later, only
   improvements are kept. The best plan seen is saved.
6. **Compare and report (RQ3).** It does this with 20 different random
   seeds per area, then tests statistically whether SA really beats
   greedy, and draws maps and charts.

### Words you will see

| Word | Meaning in simple terms |
|---|---|
| **Energy** | The "badness" score of a plan. Lower is better; 0 is perfect. It is the sum of the 4 soft-rule penalties. |
| **Hard constraint** | A rule that can never be broken: on plantable soil, far enough from the edge, far enough from neighbours. A plan that breaks one is impossible. |
| **Soft rule** | A design wish that adds to the energy: grouping, height variety, flowers in every block, spread of structural plants. |
| **Seed** | A number that fixes the random choices. The same seed always gives the same result, which is why the results are reproducible. 20 seeds means 20 independent tries. |
| **Capacity N** | The largest number of plants that fits in all 20 seeds. |
| **Greedy** | The one-by-one placement (step 4). |
| **SA** | Simulated Annealing, the improvement step (step 5). |
| **Restarts** | Running greedy many times with different seeds and keeping the best. This is the fair comparison for SA: same time, simpler method. |
| **Variant** | The same experiment with one setting changed (E3), to see if the results still hold. |
| **Improvement I** | How much lower SA's energy is than its greedy start, in %. |

### Which file does what

| File in `src/` | Its job (step above) |
|---|---|
| `plant_data.py` | Reads the CSV and the report (1) |
| `geometry.py` | Builds the grid and the three bed shapes (2) |
| `capacity.py` | Plant counts per species and the capacity search (3) |
| `rules.py` | The hard rules and the 4 soft rules, the slow but simple version |
| `state.py` | The same rules, fast version, used while placing (4, 5) |
| `greedy.py` | One-by-one placement (4) |
| `annealing.py` | Simulated Annealing (5) |
| `experiments.py` | Runs everything for all seeds and areas (6) |
| `analysis.py` | Statistics: Wilcoxon, McNemar, Holm (6) |
| `plots.py` | Maps and charts (6) |
| `run.py` | The command you type: ties it all together |
| `e3_summary.py` | Collects all E3 variants into one table |

---

## 1. One-time setup (about 5 minutes)

### 1.1 Check your Python version

    python3 --version

You need **Python 3.11 or newer**. The code uses `tomllib`, which only
exists from 3.11 on.

If the version is older (for example 3.9), install a new one, using
either of these:

- Download it from https://www.python.org/downloads/ and run the
  installer, or
- With Homebrew: `brew install python@3.12`

Then close and reopen Terminal and check again.

*What happens:* nothing changes yet. You are only checking which Python
your Mac uses.

### 1.2 Go to the project folder

    cd ~/Desktop/PlantLayout

### 1.3 Create a virtual environment (a private Python for this project)

    python3 -m venv .venv
    source .venv/bin/activate

Your prompt now starts with `(.venv)`. That means it worked.

*What happens:* a hidden folder `.venv` is created inside the project. It
holds a separate copy of Python just for this project, so the packages
you install don't mix with anything else on your Mac. It is not uploaded
to GitHub.

### 1.4 Install the packages

    pip install -r requirements.txt

*What happens:* `pip` downloads the six packages listed in
`requirements.txt` into `.venv`:

- **numpy:** fast number arrays (the grid and the distances)
- **scipy:** the edge-distance map and the statistics tests
- **pandas:** the result tables
- **matplotlib:** the maps and charts
- **tabulate:** pretty tables in `hypotheses.md`
- **pytest:** runs the tests

---

## 2. Every time you open a new Terminal

    cd ~/Desktop/PlantLayout
    source .venv/bin/activate

Without this, Python won't find the packages.

*What happens:* `cd` moves Terminal into the project folder, and
`source` switches on the project's private Python.

---

## 3. Check that everything works

    python -m pytest -q

Expected last line: `41 passed`. If something fails, see section 9.

*What happens:* pytest runs 41 small checks in `tests/` in a few seconds.
They check things like:

- the data is read correctly (17 taxa, 100 plants);
- a plant too close to the edge or to a neighbour counts as a violation;
- the fast score (`state.py`) gives exactly the same numbers as the slow,
  simple score (`rules.py`), after thousands of random moves;
- SA never returns a plan that breaks a hard rule.

If all pass, the code works on your Mac the same way as on mine.

---

## 4. Quick test run (about 30 seconds)

    python -m src.run --quick

This uses 3 seeds and a short SA run. It is only for checking, not for
your report. The results go to `results/<date_time>/`.

*What happens:* the same steps as a full run (section 5), just smaller,
so you can see the whole process quickly.

---

## 5. Full runs (for the report)

Times are rough, on a normal laptop.

| What | Command | Time |
|---|---|---|
| Main experiment (capacity, E1, E2, restarts, 97-plant run) | `python -m src.run --out results/baseline` | about 15 min |
| E3: max pair rule | `python -m src.run --variant pair_max --out results/e3_pair_max` | about 5 min |
| E3: upper planting distance | `python -m src.run --variant spacing_upper --out results/e3_spacing_upper` | about 4 min |
| E3: spacing as a soft rule | `python -m src.run --variant spacing_soft --out results/e3_spacing_soft` | about 25 min |
| E3: 10 cm grid | `python -m src.run --variant grid_10cm --out results/e3_grid_10cm` | about 15 min |
| E3: chicory fallback 60 cm | `python -m src.run --variant fallback_60 --out results/e3_fallback_60` | about 5 min |
| E3: chicory excluded | `python -m src.run --variant exclude_sativum --out results/e3_exclude_sativum` | about 5 min |
| E3: normalized weights | `python -m src.run --variant weights_normalized --out results/e3_weights_normalized` | about 5 min |
| E3: no grouping rule | `python -m src.run --variant no_grouping --out results/e3_no_grouping` | about 5 min |
| Budget check, max pair rule | `python -m src.run --variant pair_max_restarts34 --out results/e3_pair_max_restarts34` | about 8 min |
| Budget check, normalized weights | `python -m src.run --variant weights_normalized_restarts --out results/e3_weights_normalized_restarts` | about 7 min |

### What a run does, in order (and what you see on screen)

| On screen | What is happening |
|---|---|
| `PILOT: excluding ['Epilobium ...'] (97 listed plants)` | Epilobium is left out because it has no traits. 97 of the 100 plants remain. |
| `capacity rectangle: N = 153 (40s)` | Capacity search (step 3) for the rectangle is done: 153 plants fit in all 20 seeds. The time in brackets counts from the start. Then the same for `path` and `hole`. |
| `rectangle seed 0 done (95s)` | For seed 0 on the rectangle, it has now run greedy (hardest plants first), greedy in random order (E1), SA starting from the greedy plan (E2), and 17 greedy restarts (budget check). It repeats this for seeds 0-19 and all three areas. |
| (no lines for a while) | It runs the same once more at the supplied list size (97 plants), for E1 and E2. |
| `Done in 900s. Results: ...` | Finished. All files are written, and the content of `hypotheses.md` is printed below this line. |

How the main numbers come about:

- **Capacity:** first a quick area check gives an upper limit (all
  plants as discs must fit into the bed area). Then the program halves
  the range again and again (bisection) until it finds the largest N
  where greedy places every plant in all 20 seeds. Finally it checks
  N-1 and N+1 to be sure.
- **Energy and improvement:** for every seed, the energy of the greedy
  plan and of the SA plan are stored. Improvement = how much lower SA is.
- **p-values:** the Wilcoxon test asks: across the 20 seeds, is SA
  lower *consistently*, or could it be luck? A small p (below 0.05)
  means it is consistent. Holm correction adjusts p because three areas
  are tested at once.

### What each E3 variant tests

| Variant | The one thing it changes | Question it answers |
|---|---|---|
| `pair_max` | Neighbours must be max(d_i, d_j) apart instead of the average | Do results hold with stricter spacing? |
| `spacing_upper` | Uses the upper planting distance (Pflanzabstand bis) | Same, with even more space per plant |
| `spacing_soft` | Plants may be as close as half the distance, with a penalty | Can 500 plants fit, and at what price? |
| `grid_10cm` | 10 cm squares instead of 20 cm | Does the grid size change the results? |
| `fallback_60` | Chicory gets 60 cm instead of 50 cm | Does our guess for the missing value matter? |
| `exclude_sativum` | Chicory removed completely | What if that taxon is left out? |
| `weights_normalized` | Each soft rule weighted so they are equally loud | Do equal weights hide some rules? |
| `no_grouping` | Grouping rule switched off | Which rule is SA really improving? |
| `*_restarts*` | Same as above, plus the restart comparison | Does SA still beat simple restarts there? |

**Collect all E3 runs into one table** (after the runs above):

    python -m src.e3_summary results/baseline results/e3_*

This writes `results/e3_summary.csv` and prints the table.

*What happens:* it reads `records.csv` from each run folder and puts
capacity, SA improvement and the median energy terms of all variants
side by side.

**Run everything in one go** (about 1.5 hours; you can leave the Mac
alone, but don't let it sleep):

    python -m src.run --out results/baseline
    for v in pair_max spacing_upper spacing_soft grid_10cm fallback_60 exclude_sativum weights_normalized no_grouping pair_max_restarts34 weights_normalized_restarts; do
      python -m src.run --variant $v --out results/e3_$v
    done
    python -m src.e3_summary results/baseline results/e3_*

Tip: to stop the Mac from sleeping during long runs, put `caffeinate -i`
in front of a command, for example `caffeinate -i python -m src.run`.

---

## 6. Where the results are

Each run folder (for example `results/baseline/`) contains:

| File | What it is |
|---|---|
| `hypotheses.md` | **Start here.** All tables: capacity, H1-H3, budget check, stability, violations, monthly coverage |
| `capacity.csv` | Plants that fit per area (RQ2) |
| `plant_counts.csv` | How many plants of each taxon at that capacity |
| `records.csv` | One row per area, seed and method, with every energy term |
| `monthly_coverage.csv` | Share of blocks with flowers, per month |
| `stability.csv` | How different the plans from different seeds are |
| `figures/map_*.png` | Planting maps, greedy next to greedy + SA |
| `figures/improvement.png` | SA gain per seed (E2) |
| `figures/monthly_coverage.png` | Flowering coverage per month |
| `figures/trace_*.png` | SA energy over the iterations |
| `layouts/*.csv` | Coordinates of every plan (x, y, taxon) |
| `config.toml` | The exact settings used (for reproducibility) |

The `results/` folder is not uploaded to GitHub (see `.gitignore`).
Back it up yourself if you need it.

---

## 7. Changing settings

All settings are in `config/example_C.toml`. The ones you will most
likely change after Marco answers:

| Setting | Where in the file | Example |
|---|---|---|
| Pair rule | `[model] pair_rule` | `"mean"` or `"max"` |
| How strict spacing is | `[model] hard_spacing_factor` | `1.0` = strict, `0.5` = soft |
| Rule weights | `[weights]` | `height_structure = 6.3` |
| Epilobium spacing | `[spacing_fallbacks_cm]` | `"Epilobium angustifolium 'Album'" = 40` |
| Include Epilobium again | delete the line under `[pilot]` | (only once all its traits are known) |
| Seeds | `[randomness] seeds` | 20 seeds is the proposal setting |
| SA length | `[optimization] iterations` | `20_000` |

Write every change and its reason into `DECISIONS.md`.

*What happens:* nothing runs when you edit the file. The next
`python -m src.run` reads the new settings, and a copy is saved as
`config.toml` in that run's results folder, so you always know which
settings produced which results.

---

## 8. When Marco sends a new plant list (for example list A)

1. Copy the files into `data/raw/`, for example:
   `Plant_traits_list_A.csv` and `optimization_report_A.txt`
2. Open `config/example_C.toml` and add:

        [lists.A]
        traits_csv = "data/raw/Plant_traits_list_A.csv"
        optimization_report = "data/raw/optimization_report_A.txt"

3. Run:

        python -m src.run --list A --out results/list_A

   *What happens:* exactly the same steps as for list C, only with the
   new CSV and report. Every row in `records.csv` gets `plant_list = A`.

4. If the run stops with a message about a missing planting distance,
   add a fallback under `[spacing_fallbacks_cm]` or exclude the taxon
   under `[pilot]`, and write the reason into `DECISIONS.md`.

---

## 9. Problems and fixes

| Problem | Fix |
|---|---|
| `ModuleNotFoundError: No module named 'tomllib'` | Python is older than 3.11; see 1.1 |
| `ModuleNotFoundError: No module named 'numpy'` (or scipy, pandas) | You forgot `source .venv/bin/activate` (section 2) |
| `command not found: python` | Use `python3` instead, or activate the venv first |
| `KeyError` with a variant name | The name must exist as `[variants.<name>]` in the config |
| A run complains about a missing spacing value | Add a fallback in `[spacing_fallbacks_cm]` (section 8, step 4) |
| A run seems stuck | Long runs print progress after every seed; the soft-spacing capacity search takes several minutes before the first line |
| The Mac went to sleep and the run stopped | Run again with `caffeinate -i` in front |

---

## 10. Save your work to GitHub

    cd ~/Desktop/PlantLayout
    git checkout -b update-2026-11-19
    git add -A
    git commit -m "Fix rule bugs, fast energy, E1-E3, soft spacing, docs"
    git push -u origin update-2026-11-19

*What happens:* `checkout -b` makes a new branch (a separate line of
work, so the old version on GitHub stays safe), `add` marks all changed
files, `commit` saves a snapshot with a message, and `push` uploads it to
GitHub. Git will show the files as moved, because they used to be in an
inner `PlantLayout/` folder. That is expected.

After that, for later changes:

    git add -A
    git commit -m "Short description of what you changed"
    git push

---

## More reading in this folder

- `README.md`: short overview of the code
- `DECISIONS.md`: every modeling decision and why
- `notes/worklog.md`: every change, which file it is in, and why
- `notes/research_answers.md`: answers to RQ1-RQ3 with the pilot results
- `notes/rule_catalogue.md`: RQ1 draft (add your sources)
