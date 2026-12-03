# Plan viewer: what it is, how it works, where its data comes from

Written by Claude for Tapas, 2026-11-20.

- File: `results/plan_viewer.html` (open it in any browser).
- Online copy (private until you share it):
  https://claude.ai/artifact/XUK1KPx3u82M9yMvV7X392
- Code: `src/make_viewer.py` (data) and `src/viewer_template.html` (the
  page).

---

## 1. What it is for

The viewer is for **looking at the plans**, mainly at the meeting with
Marco. The proposal has no expert reference plan, so a person has to look
at the plans and judge whether they are reasonable. The viewer shows the
greedy plan and the SA plan side by side, for each bed and seed, and lets
you switch what the colours mean.

| Colour by | What you see | What it helps you check |
|---|---|---|
| **Plant type** | Structural plant, companion, ground cover, unclassified | Are the structural plants spread over the bed? |
| **In bloom** + month slider | Plants in bloom that month in blue; bed blocks with no flowers in light red | Does every part of the bed flower every month? (local flowering rule) |
| **Groups** | Same-species groups: right size / off by 1-2 / far off | Do species stand in their natural group size? (grouping rule) |
| **Height** | Light blue = low, dark blue = tall | Do tall and low plants mix, or is the bed a flat plateau? (height rule) |
| **SA changes** | Plants SA moved or swapped, with arrows from the old spot | What did SA actually change? |

Click a plant to see its traits: type, planting distance, height, bloom
months, sociability, and its group status.

### Compare (added 2026-11-30)

The **Compare** switch chooses which two plans stand side by side:

| Compare | Left | Right | "Show" list |
| --- | --- | --- | --- |
| **Greedy vs. SA** | greedy plan | the same plan after SA | seeds 0-4 |
| **Alternative plans** | the best plan of all seeds | plan 2 or plan 3: good (at most 3 % worse) and as different as possible | plan 2, plan 3 |
| **Constraint programming** (only with `--cp`) | CP plan (hard rules only) | greedy + SA with the same plants, or the CP plan after SA | 153 plants vs. greedy + SA; 153 plants CP → CP + SA; 199 plants CP → CP + SA |

The tiles above the plans adapt: plant numbers (with our capacity when a CP
plan holds more), both scores and the % difference, and either "what SA
changed" (when the right plan comes from the left one) or how far apart the
two plans are. "SA changes" colouring only appears when the right plan is
the left plan after SA. A short text under the controls says what the
comparison shows.

## 2. The month slider

**What it does:** it shows one month of the season at a time (April to
October for list C). Plants in bloom that month are blue. The bed is cut
into squares of about 1.8 m (the same blocks the flowering rule uses), and
a square with no plant in bloom turns light red.

**What it helps with:** you can see the flowering rule working.

- May to September: no red squares, so every part of the bed has flowers.
- April: only Cardamine flowers (5 plants), so 12 of 17 squares are bare.
- October: only Hieracium umbellatum flowers, so 14 squares are bare.

This shows directly why the flowering penalty stays at about 0.22. The gap
comes from the plant list, not from the placement, and SA cannot fix it.
It is a good thing to show Marco when you talk about the plant list.

**Bug found and fixed (2026-11-20):** in the first version the slider was
greyed out and locked unless you first clicked "In bloom", and nothing on
the page said so. It looked broken. Now the slider always works, and
moving it switches the colours to "In bloom" automatically. A hint under
the slider says what it does. Tested in Chrome: moving to October from
"Plant type" switches to "In bloom" and shows 14 bare squares; moving to
April shows 12.

---

## 3. Where the data comes from

Nothing is downloaded from the internet and nothing is sent anywhere. All
data comes from files already in your project folder:

| Data in the viewer | Read from | By |
|---|---|---|
| Plant positions of every plan | `results/baseline/layouts/<bed>_seed<N>_greedy_constrained.csv` and `..._greedy_sa.csv` (columns x_m, y_m, taxon) | `Setup.layout()` in `src/report_figures.py` |
| Scores (total and per rule) | `results/baseline/records.csv` | `Setup.record()` |
| Number of plants per bed | `results/baseline/plant_counts.csv` | `Setup.__init__()` |
| Settings used for the run (excluded taxa, fallback spacing, grid size) | `results/baseline/config.toml` | `Setup.__init__()` |
| Plant traits (spacing, height, bloom months, sociability) | `data/raw/Plant_traits_list_C.csv` | `load_dataset()` in `src/plant_data.py`, then `RuleContext.build()` in `src/rules.py` |
| Plant type (structural plant etc.) | `data/raw/optimization_report_C.txt` | `load_report_functional_types()` in `src/plant_data.py` |
| Bed shape (path, hole) | Built in code, not read from a file | `build_geometry()` in `src/geometry.py` |
| Group status (right / close / far off) | Calculated from the positions | `_groups()` and `_level()` in `src/report_figures.py`, the same as figure 2 |

The traits are exactly the values the optimizer used. Height is the mean
of the lower and upper flower height, in cm. Bloom months run from
"Blütezeit von" to "Blütezeit bis". Chicory var. sativum shows its 50 cm
fallback spacing, marked as a fallback.

## 4. How it was made (step by step)

1. **`python -m src.make_viewer`** runs `src/make_viewer.py`.
2. It loads the finished run (`results/baseline`) with the same `Setup`
   class the report figures use, so the viewer and the figures always show
   the same numbers.
3. For each bed and seeds 0-4, it reads the greedy plan and the SA plan,
   converts the positions from metres to grid cells (20 cm), works out
   each plant's group and its status, and takes the scores from
   `records.csv`.
4. It writes all of this into one compact JSON block (about 65 KB): the
   17 taxa with their traits, plus for each bed the mask, block size and
   30 plans.
5. It opens `src/viewer_template.html`, the page with all its layout and
   JavaScript, and replaces the placeholder `__DATA__` with that JSON.
6. It saves the result as `results/plan_viewer.html`: one self-contained
   file of about 80 KB.
7. In the browser, the page's JavaScript draws both beds as SVG (one disc
   per plant, radius = half the planting distance) and redraws them each
   time you change the bed, seed, colour mode or month.

The only thing loaded from the internet is the font (Google Fonts).
Offline, the browser uses the Mac's normal fonts and everything else works
the same.

The online copy is the same file, published as a private page on
claude.ai. It does not update by itself. After a new run, rebuild the
local file and ask Claude to republish it.

## 5. Rebuild after new runs

    python -m src.make_viewer                  # seeds 0-4 from results/baseline
    python -m src.make_viewer --seeds 10       # more seeds (bigger file)
    python -m src.make_viewer --run results/e3_pair_max --out results/viewer_pair_max.html
    python -m src.make_viewer --cp             # + constraint programming plans (needs ortools, about 2 min)
    python -m src.make_viewer --no-alternatives

The last line makes a viewer for an E3 variant, for example the stricter
spacing rule. Note that the variant runs don't save greedy restarts, but
the viewer only needs the greedy and SA plans, so it works for every
variant.

## 6. Limits

- Only seeds 0-4 are included, to keep the file small.
- Only list C so far.
- Plant type colours use 4 groups, not 17 species. That many colours
  would be impossible to tell apart. Click a plant to see its species.
- The page is for looking, not editing: you cannot move plants by hand.
