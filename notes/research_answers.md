# PlantLayout: Answers to the Research Questions (Pilot, List C)

Nov 21, 2026 (after the audit rerun) · Tapas Talati

This is a copy of the claude.ai doc of the same name:
https://claude.ai/artifact/BRoEkwLzE6DBwT6ENgXJNE

All numbers are from the rerun after the audit (`notes/research_audit.md`):
1,860 runs, 0 hard-constraint violations. Values are given as
rectangle / path / hole.

## Summary

Answer to the main research question: seven rules can be formalized with
the trait data (three hard, four soft). Greedy insertion followed by SA
produces feasible plans in every run, and SA scores better than greedy
alone in every baseline run. How large that gain is depends mainly on two
things: how long SA runs, and how strict the spacing and weights are.

- **RQ1:** three hard constraints and four soft rules. With list C, only
  grouping really varies between plans. Height and structural spread are
  already met by greedy. The flowering penalty has a floor set by the
  plant list.
- **RQ2:** 153 / 137 / 137 plants fit, far below the target of 500. The
  design rules cost 26-30 % of the plants a pure packing would fit. 500
  fit only if spacing becomes a soft rule, and then 98 % of plants stand
  closer than recommended.
- **RQ3:** SA improves every baseline run, by a median of 5.4 / 6.2 /
  5.4 % with 20,000 iterations and 12.9 / 12.8 / 11.4 % with 100,000. At
  equal time, it beats greedy restarts by a small margin with the basic
  rules and by a large one with stricter rules.
- **Hypotheses:**
  - H1, part 1 (positive gain in every bed): supported.
  - H1, part 2 (larger gain on path and hole): **not supported**.
  - H2: supported.
  - H3a (fewer failed placements with the constrained order): supported.
  - H3b (lower energy with the constrained order): not supported.

Status against the proposal: everything that can be built is done as a
pilot (Epilobium excluded, list C only). Still open: the SA length for the
final runs, the literature-based rule catalogue (RQ1), and Marco's answers.

## RQ1: Which rules can be formalized, and hard or soft?

Answer: three rules are hard constraints and four are soft rules. A rule
is hard only when breaking it makes the plan unbuildable, and soft when it
is a design preference that can be traded off.

| Rule | Type | Trait used | Why this type | Status in list C |
| --- | --- | --- | --- | --- |
| Centre on a plantable cell | Hard | Area mask | A plant on a path or in a hole cannot be planted | Always met |
| Edge clearance d_i/2 | Hard | Pflanzabstand (lower value) | Marco confirmed half the planting distance to the edge | Always met |
| Pair spacing (d_i + d_j)/2 | Hard | Pflanzabstand | Closer plants compete for light and space | Always met; decides capacity |
| Grouping | Soft | Geselligkeitsstufe I-III | Group size is a designer's preference, not a physical limit | The main term SA improves (0.10 → 0.09, or 0.07 with longer SA) |
| Height structure | Soft | Flower height | A uniform plateau looks dull, but it is still a valid bed | Almost always met (about 0.004) |
| Local flowering | Soft | Bloom months | Flowers everywhere through the season is a goal | Floor of about 0.22, set by the plant list |
| Structural plants spread | Soft | Functional type (report) | Clumped framework plants are a design flaw, not an error | Always 0; cannot fail while spacing is hard |

My view on the main finding: the rule model works, but with list C only
grouping really separates good plans from bad ones. Height and structural
spread are already satisfied by greedy. This is a real result for RQ1: it
shows which rules are binding for this kind of list.

Monthly coverage confirms the flowering floor. From May to September,
94-100 % of the bed blocks have a plant in bloom. In April only 23-28 %
do, and in October about 17 %. Across the whole list, only 1 taxon blooms
in April and 1 in October, against 13 in June. Greedy and SA give the same
coverage, so placement cannot fix this; only the plant list can.

Rules the data could support next:
- flower colour contrast between neighbours (Blütenfarbe has values for all taxa);
- spreading habit (Wuchsverhalten) as a spacing adjustment.

Site traits such as light and soil moisture only matter if an area has
zones.

**Ask Marco:** is there a viewing side, or are there site zones? **Tapas:**
read the sources and finish `notes/rule_catalogue.md`.

## RQ2: How many plants fit, and how is the area filled?

Answer: 153 / 137 / 137 plants fit, which is 27-31 % of the 500 target.
The share of every taxon stays within 0.44 percentage points of the
supplied list.

| Area | Plantable area | Disc screen (upper bound) | Pure packing greedy | Rule-driven greedy (used) | Loss to rules |
| --- | --- | --- | --- | --- | --- |
| Rectangle | 50 m² | 299 | 220 | 153 | 30 % |
| Path | 46 m² | 277 | 185 | 137 | 26 % |
| Hole | 46 m² | 277 | 185 | 137 | 26 % |

How it is filled:
- For any total N, the largest-remainder method gives the counts per taxon.
- Capacity is the largest N for which the rule-driven greedy places every
  plant in all 20 seeds. N-1 and N+1 are checked too (figure 4 shows the
  whole curve).
- All 500 plants would need 83 m² of discs at the lower planting distance,
  more than the 50 m² bed.

Why the capacity is limited:
- Lathyrus pratensis (80 cm spacing) takes half of the disc area.
- The greedy places each plant for the best design score, not for the
  tightest packing.

**If spacing is a soft rule, 500 plants fit** (E3 `spacing_soft`: plants
may stand as close as half the recommended distance, and every shortfall
is penalized). Capacity rises to 500 / 433 / 465. But then 98 % of plants
stand closer than recommended, typically at 57 % of the recommended
distance.

**Ask Marco:** capacity from the rule-driven greedy, or fill densely first?
Are the Pflanzabstand values strict minima?

## RQ3 and hypotheses: how much does SA help?

Answer: SA lowers the score of every greedy plan. With the 20,000
iterations from the upstream config, the median gain is 5.4 / 6.2 / 5.4 %
(about 0.02 score units). With 5× the iterations it is 12.9 / 12.8 /
11.4 %, better in all 60 seeds, so the original SA length was too short.

| Hypothesis | Test | Rectangle | Path | Hole | Verdict |
| --- | --- | --- | --- | --- | --- |
| H1 part 1: positive median gain in every bed | Median I, one-sided paired Wilcoxon, Holm, effect size r | 5.4 % (p < 0.001, r = 1.0) | 6.2 % (p < 0.001, r = 1.0) | 5.4 % (p < 0.001, r = 1.0) | Supported |
| H1 part 2: gain larger on path and hole | One-sided Mann-Whitney vs. rectangle, Holm | — | p = 0.41 | p = 0.41 | **Not supported** (Kruskal-Wallis p = 0.68) |
| H2: at least 75 % of runs improve | Share of 20 seeds | 100 % | 100 % | 100 % | Supported |
| H3a: constrained order fails less often | Exact McNemar on failures, capacity N | 0 vs 17 of 20 failed (p < 0.001) | 0 vs 17 (p < 0.001) | 0 vs 14 (p < 0.001) | Supported |
| H3b: constrained order gives lower energy | Wilcoxon at N = 97, where both orders succeed | 0.348 vs 0.318 | 0.351 vs 0.349 | 0.348 vs 0.335 | Not supported |
| Budget check: SA beats greedy restarts | 17 restarts with the same time, Wilcoxon, Holm | SA better in 85 % (p = 0.005, r = 0.72) | 70 % (p = 0.009, r = 0.60) | 80 % (p = 0.005, r = 0.72) | SA wins, by a small margin |

More results:

- **At the supplied list size (97 plants):** SA improves by 8.1 / 8.1 /
  7.6 %, and 100 % of runs improve.
- **Hard constraints:** 0 violations in all 1,860 runs.
- **Plan stability:** plans from different seeds differ by about 1.1 m on
  average (mean distance to the nearest plant of the same taxon), for
  greedy and for SA alike.

My view on what this means:

- **SA works, and needs more time than the upstream config gives it.**
  Tune the number of iterations from the energy curve before the final
  runs.
- **H1's second part should be reported as not supported.** The narrow
  areas do not make SA more useful, at least in these geometries.
- **The budget check favours SA, but by a small margin** (about 0.01
  score units), and it changed when the greedy order was corrected.
  Report it with that caveat. With stricter rules SA wins by far (next
  section).
- **H3 is two results.** The constrained order makes placement possible,
  but does not give better designs.
- **H1 can hardly fail,** because SA keeps the best plan seen. Report the
  effect size and consistency, not only the p-value.

## E3: How robust are the results?

Answer: capacity and SA's gain both depend strongly on the modeling
choices, and every choice keeps zero hard violations.

Median SA gain per variant (median of the 3 areas; range from lowest to
highest area):

| Variant | Median gain | Range |
| --- | --- | --- |
| Pair rule max | 29.9 % | 28.4-32.6 |
| Upper planting distance | 22.8 % | 16.7-24.5 |
| Normalized weights | 16.9 % | 16.1-18.1 |
| SA 100,000 iterations | 12.8 % | 11.4-12.9 |
| Chicory excluded | 12.4 % | 11.1-12.8 |
| **Baseline** | **5.4 %** | **5.4-6.2** |
| Chicory fallback 60 cm | 3.9 % | 3.7-4.9 |
| 10 cm grid | 3.6 % | 3.6-3.8 |
| Spacing as a soft rule | 3.5 % | 3.3-4.6 |
| Grouping weight 0 | 0.6 % | 0.4-1.3 |

| Variant (one change vs. baseline) | Capacity N (rect / path / hole) | Runs improved by SA |
| --- | --- | --- |
| Baseline | 153 / 137 / 137 | 100 / 100 / 100 % |
| Pair rule max(d_i, d_j) | 110 / 101 / 104 | 100 / 100 / 100 % |
| Upper planting distance | 88 / 76 / 79 | 100 / 100 / 100 % |
| Scale-normalized weights | 151 / 137 / 135 | 100 / 100 / 100 % |
| Chicory excluded | 189 / 150 / 160 | 100 / 100 / 100 % |
| Spacing as a soft rule (floor 0.5) | 500 / 433 / 465 | 100 / 100 / 95 % |
| Chicory fallback 60 cm | 148 / 137 / 137 | 95 / 100 / 100 % |
| 10 cm grid | 186 / 166 / 168 | 95 / 95 / 100 % |
| Grouping weight 0 | 153 / 137 / 137 | 90 / 80 / 90 % |
| SA 100,000 iterations | 153 / 137 / 137 | 100 / 100 / 100 % |

What this shows:

- **Stricter spacing makes SA much more useful.** Height neighbourhoods
  get thin, and greedy leaves a lot to fix (height term about 0.05
  instead of 0.004).
- **Normalized weights triple SA's gain.** Equal weights let grouping
  dominate.
- **SA length matters as much as any modeling choice:** 5× the iterations
  more than doubles the gain.
- **The chicory fallback barely matters.** Excluding chicory frees space
  for 6-24 % more plants of the other taxa.
- **A finer grid fits about 20 % more plants,** but SA has fewer moves per
  plant, so its gain shrinks.
- **Without grouping, SA does almost nothing.** Grouping is the main lever
  in the baseline.

**SA vs. restarts at equal time:**

| Setting | Restarts | Median E restarts | Median E SA | SA better | p (Holm) |
| --- | --- | --- | --- | --- | --- |
| Baseline | 17 | 0.325 / 0.338 / 0.333 | 0.315 / 0.329 / 0.323 | 85 / 70 / 80 % | 0.005 / 0.009 / 0.005 |
| Pair rule max(d_i, d_j) | 34 | 0.472 / 0.476 / 0.504 | 0.370 / 0.403 / 0.409 | 100 / 100 / 100 % | < 0.001 |
| Scale-normalized weights | 17 | 0.232 / 0.240 / 0.237 | 0.208 / 0.215 / 0.208 | 100 / 100 / 100 % | < 0.001 |

**Ask Marco:** which pair rule, and which weights, should be the main
setting?

## Limitations

These results are a pilot: one plant list, three simple geometries, one
taxon left out. They show improvement under the defined rules, not
horticulturally optimal plans.

- **Pilot data:** Epilobium (3 of 100 plants) is excluded because it has no
  traits; chicory var. sativum (27 % of plants) uses a 50 cm fallback.
- **One list, three areas:** conclusions hold for list C on these
  geometries only.
- **Rule model:** results depend on the rules, the thresholds (1.5 d_i, CV
  target 0.5, 1 m) and the weights. The thresholds are not yet varied.
- **Few structural plants:** that rule is noisy, and it cannot fail while
  spacing is hard.
- **SA length:** the 20,000 iterations were too few. The final runs need
  a tuned length.
- **Fixed plant count:** the count is set by the greedy before SA, so SA
  cannot add plants. The new algorithm in `notes/new_algorithm.md` would
  address this.
- **No expert reference:** the maps need the visual review with Marco.

## Open questions and next steps

**Questions for Marco** (the email draft is in the chat):

1. Epilobium has no traits: can he supply them, or may it be dropped?
2. Capacity: rule-driven greedy (about 150) or fill densely first?
3. Spacing: strict minimum? Mean or max pair rule?
4. Weights: equal, or scaled?
5. Is a new algorithm (LNS with growth) welcome, or future work?
6. Viewing side or site zones? More plant lists?

**To do for Tapas:**

- [ ] Send the questions to Marco
- [ ] Read the sources and finish `notes/rule_catalogue.md`
- [ ] Commit and push the code
- [ ] Review the maps and the plan viewer with Marco
- [ ] After Marco's answers: tune the SA length, then rerun everything
