# Using other data: other plant lists and other beds

*Written 2026-11-21 (session 7).*

The method itself (rules, greedy, SA, LNS) does not know anything about
list C or the three test beds. It works on **any plant list** and **any
bed shape**. This note shows how to give it your own data. A complete,
working example is in the project:

- `config/example_other.toml`: the settings
- `data/example_other/`: a made-up plant list (7 taxa) and three beds
  (an L-shape, a round bed with a pond, and a 0.8 m × 12 m strip)

Try it first:

    python -m src.run --config config/example_other.toml --quick --out results/other
    python -m src.report_figures --run results/other --out results/other/figures_report --skip-capacity
    python -m src.make_viewer --run results/other --out results/other/viewer.html

*What happens:* exactly the same steps as for list C, with the other
plants and the other beds. Figures, tables and the viewer are made from
whatever is in the run. Nothing is hardcoded to list C any more.

---

## 1. The plant list: two files

### 1.1 The traits file (same format as list C)

One row per trait value, with the columns
`id, scientific_name, name, allowed_type, value_str, description`.
These trait names are used:

| Trait name (`name` column) | Used for | If it is missing |
|---|---|---|
| `Pflanzabstand von` | planting distance in cm (hard rule) | **needed**: the run stops and names the taxon. Add a value under `[spacing_fallbacks_cm]` or exclude the taxon under `[pilot]`. |
| `Pflanzabstand bis` | upper distance (E3 variant only) | only that variant needs it |
| `Blüten-Hoehe_v`, `Blüten_Hoehe_b` | height (height variety rule) | the taxon is left out of the height rule |
| `Blütezeit von`, `Blütezeit bis` | bloom months (German month names, e.g. `Juni`) | the taxon counts as never flowering |
| `Geselligkeitsstufe` | group size (text must contain `Stufe I`, `II`, `III` …) | the taxon has no group rule |
| `Deutscher Name` | only for display | nothing |

The season (the months the flowering rule checks) is taken from the
list itself: from the first month any plant flowers to the last.

### 1.2 The counts: either of two ways

**A. A simple CSV (easiest for new data):**

    taxon,count,functional_type
    Testia magna,6,structural
    Testia media,14,companion
    Testia parva,30,ground cover

- `taxon` must be spelled exactly as in the traits file.
- `count` = how many plants of it the list asks for. Only the
  **proportions** matter: the counts are scaled to what fits in each bed.
- `functional_type` is optional. Accepted: `structural` / `Gerüstbildner`,
  `companion` / `Begleitart`, `ground cover` / `Bodendecker`. Structural
  plants are placed first and get the structural rule.

**B. The upstream optimizer report** (`optimization_report_*.txt`), as
for list C.

If both are given, the CSV is used.

In the config:

    [inputs]
    list_name = "other"
    traits_csv = "data/my_data/traits.csv"
    counts_csv = "data/my_data/counts.csv"

---

## 2. The bed: a mask file

A bed is a grid of 20 cm cells (or the `cell_size_m` you set). Draw it
as a text file: `1` = you can plant here, `0` = no (path, pond, wall,
outside the bed).

    # my bed (first line = top edge)
    0,0,1,1,1,1
    0,1,1,1,1,1
    1,1,1,0,0,1
    1,1,1,0,0,1

- The **first line is the top (far) edge**, like a map.
- Commas, semicolons, spaces or no separator (`001111`) all work.
- Lines starting with `#` are ignored.
- Each line = one row of cells. With 20 cm cells, 50 lines = 10 m.

You can make the file in Excel or LibreOffice: fill cells with 0 and 1,
then *Save as → CSV*.

In the config, give each bed a name and its file:

    [geometries]
    names = ["front_garden", "corner"]

    [areas.front_garden]
    mask_csv = "data/my_data/front_garden.csv"

    [areas.corner]
    mask_csv = "data/my_data/corner.csv"
    cell_size_m = 0.4   # optional: this file uses 40 cm cells

If a mask is drawn with bigger cells than the run uses (for example a
40 cm drawing and a 20 cm run), each cell is split automatically. The
ratio must be a whole number.

The names `rectangle`, `path` and `hole` without an `[areas]` entry are
still the built-in test beds.

Every run saves the exact beds it used in `results/<run>/masks/`, so the
figures and the viewer always draw the right shape later.

---

## 3. What was checked (2026-11-21)

- **New tests** (`tests/test_universal.py`, 8 tests): the made-up list
  with gaps in the traits and English types; mask files (orientation,
  separators, bad values); refining a coarse mask; and for each of the
  three odd beds the full chain capacity → greedy → SA → LNS, with
  0 hard-rule violations and the score checked against a full
  recomputation. All 62 tests pass.
- **End-to-end run** with `config/example_other.toml`: run, LNS
  experiment, all six figures (including the capacity curve) and the
  viewer.
- **Fresh computer test:** the project copied without results, a new
  Python 3.11 environment, only `pip install -r requirements.txt`. Tests,
  quick run, LNS, figures and viewer all work. Done once with the newest
  packages and once with the oldest allowed (numpy 1.26, scipy 1.11,
  pandas 2.1, matplotlib 3.8): **identical numbers**.

### Bugs found and fixed while doing this

1. `--list A` ran correctly but the figures and the viewer afterwards
   reloaded **list C** from the config. Now every run writes
   `run_inputs.json`, and all later steps read from that.
2. The figures, the LNS experiment and the viewer only knew the three
   test beds. Now they use the beds of the run.
3. Figure titles had list C results written into them (for example
   "about 150 plants fit", "only Cardamine flowers in April"). Now every
   title is computed from the run's own numbers.
4. Figure 6 always mixed in the list C comparison runs, even for a run
   on other data. Now it only adds runs with the same plant list
   (`--compare LABEL=FOLDER` to choose them).
5. The capacity curve only scanned 100 to 260 plants. Now the range
   follows the bed's capacity.
6. Square or long, flat beds got badly sized figures. Now the layout
   follows the bed's shape.
7. The viewer had the list C text and the `sativum` fallback name
   written in. Now it reads them from the run.

### A limit you should know (found with the strip bed)

If a plant needs more room than the bed is wide (half its planting
distance is more than the widest spot), it can **never** be placed.
Because the counts keep the list's proportions, the capacity of that bed
stops where the list first asks for one of these plants. In the example
the 0.8 m strip only takes **7** plants, because *Testia magna* (70 cm)
cannot fit. The run now prints a warning naming the plant. What to do
about it is a design question (leave the plant out for narrow beds, or
let the proportions bend), not a bug. I noted it as a question for
Marco.

---

## 4. Checklist for a new data set

1. Put the traits file, the counts CSV and the mask files in a new
   folder under `data/`.
2. Copy `config/example_other.toml`, change `[inputs]`, `[geometries]`,
   `[areas.*]` and `[spacing_fallbacks_cm]`.
3. Run with `--quick` first. Read the warnings.
4. If a taxon has no planting distance, add a fallback (and write the
   reason in `DECISIONS.md`) or exclude it under `[pilot]`.
5. Then the full run, the figures and the viewer, as in `RUN_LOCALLY.md`.
