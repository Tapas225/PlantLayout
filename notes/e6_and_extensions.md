# After reading the papers: spacing tolerance, spread rule, alternative plans, constraint programming

*Built and run 2026-11-29/30 (session 9), after Tapas read the papers. All
four are switches or separate tools: the main results do not change.*

## 1. Spacing with a tolerance (variant `spacing_tolerance`)

**Idea (Tapas):** if a plant's spacing is 60 cm, allow 55 cm with a penalty
instead of forbidding it.

**How:** hard minimum = 90 % of the recommended distance
(`hard_spacing_factor = 0.9`); every shortfall below 100 % is penalized by
the soft spacing rule (`weights.spacing = 1`).

| Bed | Capacity: strict (baseline) | Capacity: 90 % tolerance | Plants closer than recommended | Closest pair | SA gain |
| --- | --- | --- | --- | --- | --- |
| Rectangle | 153 | **180** (+18 %) | 24 % | 90 % of the distance | 11.1 % |
| Path | 137 | **162** (+18 %) | 23 % | 92 % | 10.3 % |
| Hole | 137 | **166** (+21 %) | 19 % | 90 % | 12.1 % |

(Seed 0 for the closeness numbers; 20 seeds for capacity and SA gain;
0 violations.) Compare: spacing fully soft (floor 50 %) fits 500 plants,
but 95 % of plants stand closer than recommended, median at 57 %.

**Meaning:** a small tolerance buys about a fifth more plants while most
plants keep their full spacing. A good middle ground to offer Marco.

## 2. Plants spread over the whole bed (variant `spread`)

**Idea (Tapas):** plants should be spread over the entire bed, not
concentrated in one area.

**How:** a fifth soft rule. The bed is cut into the same fixed blocks as the
flowering rule. If plants were even, each block would hold a share of the
plants equal to its share of the area. The penalty is the total variation
distance

    P_spread = 1/2 · Σ_b | n_b / N − a_b / A |

= the share of plants that would have to move to another block to make the
density even (0 = even, near 1 = all in one block). Weight 0 in the
baseline. Exact and incremental like the other rules (tested).

| Bed | Unevenness, baseline (greedy → SA) | Unevenness, with spread rule | Grouping penalty after SA (baseline → spread) | Capacity |
| --- | --- | --- | --- | --- |
| Rectangle | 11.5 % → 10.3 % | 2.9 % → **2.4 %** | 0.090 → 0.103 | 153 → 151 |
| Path | 12.7 % → 11.3 % | 3.3 % → **2.9 %** | 0.092 → 0.101 | 137 → 135 |
| Hole | 13.5 % → 11.9 % | 3.0 % → **2.4 %** | 0.092 → 0.102 | 137 → 137 |

**Meaning:** the plans become about four times more even, at the cost of
about 13 % worse grouping (spreading pulls groups apart) and 0–2 plants.
This is exactly the weight question: how much is evenness worth compared
with grouping? → Marco.

## 3. Several good, different plans (`src/alternatives.py`)

**Idea (Merrell et al. 2011, furniture layout):** turn the rule score into a
probability, p(plan) ∝ exp(−E/T), and draw several plans from it with
Markov chain Monte Carlo (Metropolis).

**What we already had:** steps 1–2. SA *is* this chain with T falling to 0,
so it ends in one plan.

**What is new:** two ways to give the designer several plans, each at most
3 % worse than the best:
- **MCMC:** Metropolis at a fixed T around the best plan (the paper's idea).
- **Seeds:** pick from the 20 independent greedy + SA runs, each time the
  plan farthest from those already picked.

| Bed | Seeds: distance of plans 2 and 3 to plan 1 | MCMC: distance of plans 2 and 3 to plan 1 |
| --- | --- | --- |
| Rectangle | 1.22 m, 1.18 m | 0.19 m, 0.10 m |
| Path | 1.16 m, 1.14 m | 0.13 m, 0.03 m |
| Hole | 1.32 m, 1.29 m | 0.09 m, 0.07 m |

(Distance = mean distance from each plant to the nearest plant of the same
species in the other plan. MCMC: 60,000 steps; temperatures from 0.5 % to
5 % acceptance were tried, all gave < 0.35 m.)

**Meaning:** in our problem MCMC only finds small variations of one plan:
the bed is full, so the hard spacing rule leaves few moves and the chain
cannot travel far without getting much worse. Independent restarts give
plans 4–6 times more different at the same quality. So the tool uses
**seeds** by default. (Merrell et al. also use parallel tempering to help
the chain travel; that would be the next step if MCMC is wanted.)

Output: `results/alternatives/alternatives_<bed>_seeds.png` (3 plans side
by side) and `.md` with the comparison.

## 4. Constraint programming (E6, `src/cp_models.py`, `src/cp_experiment.py`)

**Idea (Adamo et al. 2024, crop planting layout):** write the layout as a
constraint programming problem, in two models, and test how it scales.

**How (OR-Tools CP-SAT, hard rules only):**
- **Model A (grid):** a yes/no variable per (cell, species), exact counts,
  and "if a plant stands here, no plant may stand closer than r_i + r_j"
  (the exact Euclidean rule of our code).
- **Model B (interval boxes):** one square box of side d per plant,
  NoOverlap2D. Squares stand in for circles, so B is **stricter** than the
  real rule.
- Search: start at the greedy capacity, go up in steps of 5, then bisect,
  until CP proves "impossible" (INFEASIBLE) or the 60 s limit runs out
  (UNKNOWN). Every CP plan was checked again with our own rule checker:
  **0 violations in 138 solves.**

| Bed | Area | Greedy capacity | CP A: most plants found | | CP B (boxes) | |
| --- | --- | --- | --- | --- | --- | --- |
| 1 × 1 m | 1 m² | 2 | 2 | proven max | 2 | proven max |
| 2 × 1 m | 2 m² | 4 | 7 (+75 %) | proven max | 4 | proven max |
| 2 × 2 m | 4 m² | 11 | 13 (+18 %) | proven max | 11 | proven max |
| 3 × 2 m | 6 m² | 19 | 27 (+42 %) | proven max | 20 | proven max |
| 4 × 3 m | 12 m² | 34 | 51 (+50 %) | time limit | 45 | proven max |
| 5 × 4 m | 20 m² | 55 | 83 (+51 %) | time limit | 76 | time limit |
| 5 × 5 m | 25 m² | 77 | 101 (+31 %) | time limit | 94 | time limit |
| Rectangle | 50 m² | 153 | **199 (+30 %)** | time limit | 169 | time limit |
| Path | 46 m² | 137 | **179 (+31 %)** | time limit | 153 | time limit |
| Hole | 46 m² | 141* | **182 (+29 %)** | time limit | 147 | time limit |

\*Greedy capacity here uses 5 seeds (137 in the main runs with 20 seeds).

Runtime at the greedy capacity: Model A 0.01 s (1 m²) → about 4 s (full
bed); Model B fast on small beds but 20–40 s on the full beds. Above
about 6 m² neither model can prove the maximum within 60 s.

**What CP does not do: the design rules.** Same 153 plants, rectangle,
seed 0 (rule score, lower = better):

| Plan | Rule score |
| --- | --- |
| CP model A | 0.591 |
| Greedy | 0.317 |
| Greedy + SA | 0.309 |

**Can SA repair a CP plan with more plants?** (rectangle, seed 0)

| Plants | CP plan | CP + SA 20,000 | CP + SA 100,000 |
| --- | --- | --- | --- |
| 153 | 0.591 | 0.362 | **0.307** |
| 175 | 0.603 | 0.412 | 0.371 |
| 199 | 0.599 | 0.462 | 0.437 |

**Meaning for RQ2:**
1. Greedy's capacity is **not** the true maximum of the hard rules. CP
   proves the maximum on small beds and finds about 30 % more plants on
   the full beds. Greedy loses space because it places each plant where
   the *design* score is best, not where it packs tightest (pure packing
   fits 220 on the rectangle).
2. There is a **trade-off** between how many plants and how good the
   design: with 153 plants the design score is about 0.31, with 175 about
   0.37, with 199 about 0.44. The capacity question is therefore "how many
   plants for how much design quality", not one number.
3. CP alone is not a planting method: its plans keep the hard rules but
   score about twice as badly on the design rules. As a **start for SA**
   it works (at 153 plants CP + SA reaches the greedy + SA score, with
   longer SA).
4. Scaling (as in Adamo et al.): exact proofs only up to about 6 m²; on
   the real bed sizes CP finds good packings fast but cannot prove the
   maximum within a minute. Model B is stricter and slower on big beds.

## How to run

See RUN_LOCALLY.md section 5f. CP needs `pip install -r requirements-optional.txt`.

## Questions for Marco (new)

- Is a spacing tolerance (e.g. 90 %) acceptable? It gives about 18 % more plants.
- Should the spread rule be in the main setting, and how much weight
  against grouping?
- Is the capacity a single number, or "plants vs. design quality"
  (the CP + SA trade-off)?
- Is the CP check in scope for the report, or an outlook?
