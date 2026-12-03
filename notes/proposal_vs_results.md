# Earlier proposal (Nov 13) vs. what was done

*Written 2026-11-21 (session 8). Use this when you rewrite the proposal
text for the report.*

## Fixed in the code

| Promised in the proposal | Status |
|---|---|
| "median, interquartile range and **bootstrap confidence interval**" | Was missing. Now in `src/analysis.py` (`bootstrap_median_ci`: percentile bootstrap of the median, 10,000 resamples, fixed seed). Added to the H1/H2 table, the restart table (`hypotheses.md`) and the E4 table (`e4.md`). |
| SA parameters "will be tuned using pilot runs" | Pilot done: `src/sa_length_pilot.py` → `results/pilot_sa_length/` (see below). |
| "The proportion of plants depending on such fallback values will be reported" | Was missing. Now a table in `hypotheses.md` and `fallback_share.csv`: 27.8 % of the supplied list (27 of 97) and 28 % at capacity (43 of 153, 38 of 137) are chicory on the 50 cm fallback. |
| Maps "colored by flowering month and scaled according to height" | The viewer colours by bloom and by height. The height colours were fixed to 10–120 cm; list C is really 15–80 cm, so the colours were squeezed. Now they follow the plant list. Deviation kept: the discs are sized by the space a plant needs, not by height, because that shows whether the spacing rule holds. |

### Bootstrap results (baseline, median gain of SA over greedy, 95 % CI)

| Bed | Median | 95 % CI |
|---|---|---|
| Rectangle | 5.4 % | 4.5 – 7.1 % |
| Path | 6.2 % | 4.6 – 7.6 % |
| Hole | 5.4 % | 4.8 – 7.5 % |

The three intervals overlap almost completely. This is the same message
as the test for H1 part 2: no evidence that SA helps more on beds with
paths or holes.

SA vs. greedy restarts at equal time (median gain, 95 % CI):
rectangle 1.6 % (0.95 – 4.0 %), path 2.0 % (**−0.06** – 4.1 %),
hole 2.8 % (1.7 – 4.0 %). On the path bed the interval just touches 0,
so: "SA is better than restarts, but only by a small margin".

### SA length pilot (5 seeds per bed, same greedy start, auto temperature)

| Iterations | Rectangle | Path | Hole | Time per run |
|---|---|---|---|---|
| 5,000 | 3.1 % | 2.4 % | 2.1 % | 0.8 s |
| 20,000 (now) | 7.5 % | 6.0 % | 5.1 % | 3.4 s |
| 50,000 | 9.8 % | 9.0 % | 9.4 % | 8 s |
| 100,000 | 13.5 % | 11.9 % | 11.7 % | 16 s |
| 200,000 | 16.9 % | 16.0 % | 13.5 % | 32 s |

The gain has **not levelled off** at 200,000. Suggestion for Marco:
100,000 iterations for the final runs (about 16 s per run, a full
baseline in well under an hour), and 200,000 as a check (the `sa_long`
variant). For comparison, LNS at about 12 s reached 23–25 % (E4 at 5×),
more than SA at 32 s.

## Text that must change in the report (proposal ≠ results)

1. **H1, second sentence** ("larger improvements for areas with paths or
   holes"): not supported (Mann–Whitney p = 0.41 after Holm, Kruskal–Wallis
   p = 0.68, overlapping CIs). Keep the hypothesis as it was and report
   the result honestly. A likely reason: the capacity N is already
   reduced to what fits, so path and hole beds are not "tighter" for SA.
2. **SA settings**: the proposal says T0 = 10, cooling 0.9995, 20,000
   iterations. Used: T0 set automatically so that 5 % of worse moves are
   accepted at the start, cooling down to 0.001·T0 over the run. Reason:
   T0 = 10 is far larger than the score differences (about 0.001 to 0.01),
   so SA would just walk randomly. The iteration number follows the
   pilot above.
3. **Colour** and **directional height** (viewing side): not built. Colour:
   no colour data in the trait table. Viewing side: none given for the
   test beds. Mention both under limitations.
4. **Poisson-disk sampling [12]**: not used (the grid was used). Only cite
   it if you write "we used the grid instead of Poisson-disk candidates
   because …".
5. **LNS**: not in the proposal. It goes into the report only if Marco
   agrees, as an extension (RQ3 "beyond the proposal").
6. **Other plant lists**: the proposal says "all supplied lists on all
   three areas". The code can now do this (`--list`, `counts_csv`), but
   only list C exists so far.

## Computer graphics papers: what more they could give

These ideas come from my general knowledge of the papers. Read the
papers before you write anything about them (Marco's rule).

| Paper | Idea in it | Useful for us? |
|---|---|---|
| Merrell et al. 2011 [7] (furniture) | Design rules as cost terms; sampling with Metropolis–Hastings and **parallel tempering** (several chains at different temperatures that swap states); the user gets **several different good suggestions** | **Yes, two things.** (a) Several different good plans: cheap, see below. (b) Parallel tempering as a stronger SA: only if Marco wants a second extension; LNS already fills the "better search" slot. |
| Yu et al. 2011 [8] (furniture) | Learns the rules from example rooms, then optimizes with SA | **No.** There are no expert planting plans to learn from. Good for "future work". |
| Merrell et al. 2010 [9] (building layouts) | Learns from real plans, then stochastic optimization | **No**, same reason. Related work only. |
| Deussen et al. 1998 [10] (plant ecosystems) | Simulates plants competing over years; plants grow and die | **Not now.** It answers our "fixed size, one season" limit, but it is a project of its own. Future work. |
| Bridson 2007 [12] (Poisson-disk) | Fast random points with a minimum distance | **Probably no.** The grid works and was tested at 10 cm too. |

### Suggestion: "several good plans" (from [7])

A designer wants to choose from a few plans, not get one. We already
have 20 seeds per bed and `layout_distance` (how different two plans
are). A small step would pick the 3 best plans that are clearly
different from each other and show them side by side in the viewer.
That takes about half a day and no new algorithm. It also helps the
visual review with Marco. **Ask Marco first** whether he wants it.

## Full checklist: every promise of the Nov 13 proposal

✓ = done, ✗ = not done, ≠ = done differently (explain in the report).

| Proposal | Status |
|---|---|
| 20 cm grid; masks for plain, path, hole | ✓ (plus any mask file) |
| N = ρ·A, largest remainder, disc-area screen, stepwise reduction | ✓ (`capacity.csv`) |
| Hard rules: plantable cell, EDT boundary clearance, pair rule (d_i+d_j)/2 | ✓ |
| Pair rule max(d_i, d_j) as an alternative | ✓ E3 `pair_max` |
| Fallback from the closest related taxon; exclusion as an alternative | ✓ (chicory 50 cm; E3 `fallback_60`, `exclude_sativum`) |
| Share of plants on fallback values reported | ✓ (added today) |
| Four soft rules, each in [0, 1] | ✓ |
| Colour objective (optional) | ✗ no colour data |
| Directional height variant (if a viewing side is given) | ✗ no viewing side given |
| Season-wide flowering reported as a property of the list | ✓ (`season_profile.csv`) |
| Equal weights; weight sensitivity | ✓ E3 `weights_normalized`, `no_grouping` |
| Greedy: most-constrained first, functional type second, random ties, lowest-energy cell, infeasible if stuck | ✓ |
| SA: shift, swap, group moves; hard check; Metropolis; geometric cooling; best kept; incremental energy | ✓ |
| T0 = 10, cooling 0.9995, 20,000 iterations, tuned by pilot runs | ≠ automatic T0 and cooling; length pilot done today |
| Python, NumPy, SciPy, config-driven, recorded seeds | ✓ |
| 20 seeds per area; E1, E2, E3 | ✓ |
| Restart check with "the same number of objective evaluations" | ≠ matched by **computing time**. Explain: one greedy run scores every free cell for every plant, so counting evaluations would favour SA. Time is the fairer budget. |
| Metrics: energy and terms, violations, infeasible share, proportion deviation, monthly coverage, runtime | ✓ |
| Relative improvement I; median, IQR, bootstrap CI | ✓ (CI added today) |
| One-sided Wilcoxon, Holm; matched seeds for E1 | ✓ |
| H1 part 1 (SA lower than greedy) | ✓ supported |
| H1 part 2 (more gain on path and hole) | ✓ tested, **not supported** |
| H2 (at least 75 % of runs improve) | ✓ supported (100 %) |
| H3 (constrained order better than random) | partly: H3a supported, H3b not |
| Maps by flowering month and height | ≠ see above |
| Visual review with the supervisor | ✗ still to do (viewer ready) |
| All supplied lists on all three areas | ✓ possible, but only list C exists |
| Literature review extended (plant neighbourhood, density, pollinators) | ✗ your reading task |
