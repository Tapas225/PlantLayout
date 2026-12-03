# New algorithm: Greedy + Large Neighbourhood Search with Growth (LNS-G)

Status: **built and tested** on 2026-11-21 as a separate module
(`src/lns.py`). It is switched off in the main pipeline (`[lns] enabled =
false`). How to use it, the checks and the results are in `notes/lns.md`.
Discuss it with Marco before switching it on, because it goes beyond the
proposal ("greedy vs. greedy + SA is enough").

**Read section 7 first.** A check after writing this definition showed
that SA mainly needs more iterations. That weakens the first reason for
LNS, but not the second (growing beyond the greedy capacity).

---

## 1. Why a new algorithm: what the results showed

The pilot results show two weak spots of greedy + SA:

1. **SA's moves are small, so its gain is small.** SA changes one plant
   (shift), two plants (swap) or one small cluster (group move) at a time.
   In the basic setting it gains about 5-6 %, almost all of it in the
   grouping rule. It beats 17 greedy restarts with the same time, but only
   by about 0.01 score units, and that comparison changed after a small
   fix to the greedy order (see the audit). The greedy plan's mistakes are
   *regional*: a whole corner where the groups are badly sized, or tall
   plants all on one side. Fixing such a region one plant at a time needs
   many uphill steps, which SA rarely accepts at low temperature.
2. **The number of plants is frozen before optimization.** The capacity
   search fixes N with the greedy (153 on the rectangle). A pure packing
   greedy fits about 220. SA cannot add plants, so the 26-30 % capacity
   lost to the greedy's spread-out placement is never won back. That
   matters for RQ2 and Marco's target of "as many plants as possible".

**Idea:** greedy is good at *building* a region well, and SA's acceptance
rule is good at *escaping dead ends*. So repeatedly **tear down a region
of the plan and rebuild it with the greedy**, and accept or reject the
rebuilt plan with the SA rule. That is a Large Neighbourhood Search
("ruin and recreate"). Add a **growth step** that tries to fit one more
plant during rebuilding, so N can rise above the greedy's capacity.

## 2. The algorithm in plain words

1. **Start:** the greedy plan with N0 plants (as now).
2. **Repeat** until the time budget is used up:
   1. **Destroy:** pick one of four ways to remove 5-15 % of the plants:
      - *Window:* all plants in a random square of 1.5 m × 1.5 m
        (about the size of a flowering block).
      - *Worst group:* the group that is furthest from its natural size,
        plus every plant within 1 m of it.
      - *Random:* k plants anywhere (k = 5 % of N).
      - *Species patch:* all plants of one species inside a random
        2 m × 2 m square.
   2. **Repair:** put the removed plants back with the existing greedy:
      same order rule (hardest first), and each plant goes to the free
      cell with the lowest score. If a plant finds no free cell, the
      repair fails and the old plan is kept.
   3. **Accept:** with the SA rule. A better plan is always accepted; a
      worse one with probability exp(−ΔE / T), with T falling as in SA.
      The best plan seen is saved.
3. **Growth** (every G iterations): the largest-remainder rule says which
   species gets plant number N+1. Destroy a window, then repair it *with
   that extra plant*. If every plant fits, the plan now has N+1 plants and
   the search continues from there. If not, nothing changes. The plan with
   more plants always wins; among plans with the same N, the lower score
   wins.
4. **Output:** the best plan at the largest N reached, plus that N.

## 3. Formal definition

Notation as in the proposal: X = plan, E(X) = Σ_k w_k E_k(X), N = number
of plants, c(N) = largest-remainder counts for N.

```
input:  plant list, mask, weights w, start plan X0 = greedy(c(N0)), budget B,
        destroy operators D = {window, worst-group, random, species-patch}
        with probabilities p_d, temperature T0 (auto, as SA), cooling α,
        growth interval G
X, X_best ← X0, X0
for i = 1 .. until budget B is used:
    d ← draw an operator from D with probabilities p_d
    R ← d(X)                                  # removed plants
    if i mod G = 0:  R ← R + {next plant of c(|X| + 1)}   # growth step
    X' ← greedy_repair(X \ R, R)              # same scoring as greedy
    if X' is infeasible: continue             # a plant did not fit
    if |X'| > |X|: X ← X'                     # growth: always accept more plants
    else if E(X') ≤ E(X) or rand() < exp(−(E(X') − E(X)) / T): X ← X'
    if (|X|, −E(X)) > (|X_best|, −E(X_best)): X_best ← X   # more plants first, then lower score
    T ← α T
return X_best
```

Hard constraints hold at every step, because the repair uses the greedy's
feasible-cell check. Proportions stay as close as possible, because growth
always adds the plant the largest-remainder rule picks next.

Two optional extras, only if the basic version works:

- **Adaptive operators (ALNS):** operators that often lead to an
  improvement are drawn more often.
- **Region-aware repair:** in repair, also allow cells just outside the
  destroyed window, so that a region can "breathe".

## 4. Why it fits the project

- **It reuses everything we have:** the same rules and score, the same
  fast incremental energy (`state.py`), the same greedy scoring
  (`candidate_energies`), and SA's acceptance rule. New code: the four
  destroy operators, the repair loop and the growth step. About 200-300
  lines, about 1 day of work.
- **It answers open points directly:**
  - RQ3: is a bigger neighbourhood better than SA's small moves?
  - RQ2: how many plants fit if the plan may grow during optimization?
- **It is a fair comparison:** the same time budget as SA, so it can be
  compared like the restart baseline.

## 5. New experiment and hypotheses

**E4: LNS-G vs. greedy + SA**, 20 seeds per bed, same time budget.

| Part | Comparison | Test |
|---|---|---|
| E4a | LNS without growth vs. SA, same N | One-sided paired Wilcoxon, Holm, effect size r |
| E4b | LNS with growth: final N vs. capacity N0 | Median N gain; share of seeds with N > N0 |
| E4c | Proportions after growth | Max share deviation must stay < 1 percentage point |

- **H4:** at the same N and the same time, LNS reaches a lower score than
  SA in every bed (median relative gain > 0, at least 75 % of seeds).
- **H5:** with growth, LNS places more plants than the greedy capacity
  (median N > N0), without hard violations and with proportions within
  1 percentage point.

Both can fail, which makes them real hypotheses. H4 fails if regional
rebuilding is no better than small moves. H5 fails if the bed is already
full at the greedy's density.

## 6. Risks and how to handle them

| Risk | What to do |
|---|---|
| Marco says it is out of scope | Keep it as "future work" with this definition, or as a small extra experiment only |
| Repair often fails in a full bed | Larger windows, or allow repair cells just outside the window |
| Growth makes scores hard to compare (E is a mean over plants and groups) | Compare scores only at the same N (E4a); report N separately (E4b) |
| Too many parameters | Fix them on pilot seeds 100-105, as for SA, and report them |
| Time | About 1 day to build and test, about 1 hour of runs |

## 7. Check first: is it time or move size? (done, 2026-11-21)

E3 variant `sa_long`: the same 60 greedy starts, SA with 100,000
iterations instead of 20,000.

| Bed | SA gain, 20,000 iterations | SA gain, 100,000 iterations | Runtime |
|---|---|---|---|
| Rectangle | 5.4 % | 12.9 % | 2.6 s → 12.0 s |
| Path | 6.2 % | 12.8 % | 2.5 s → 11.5 s |
| Hole | 5.4 % | 11.4 % | 2.5 s → 12.2 s |

The long run was better in all 60 seeds, with a median extra gain of
6.3 %. The grouping score fell from about 0.091 to about 0.072.

**What this means:**

- **SA was mainly limited by time, not by its small moves.** The 20,000
  iterations taken from the upstream config are too few. This is the
  cheapest improvement of all: choose the number of iterations from the
  point where the SA energy curve flattens (`figures/trace_*.png`), and
  use that in the final runs.
- **Motivation 1 above is therefore weak.** It is no longer a reason for
  LNS on its own. LNS can only be judged against a *well-tuned* SA with
  the same time budget.
- **Motivation 2 (growth beyond the greedy capacity) still stands.** No
  amount of SA iterations can add plants, so this is the real reason for
  LNS-G. If the project adds one new method, the growth step is the part
  worth building.

Updated recommendation:

1. First tune the SA length (cheap, inside the proposal).
2. Then, only if Marco wants more plants than the greedy capacity, build
   LNS-G mainly for its growth step (H5), and compare its scores with the
   *tuned* SA (H4).

## 8. Related ideas to read about (read before citing)

Large Neighbourhood Search and "ruin and recreate" are established methods
from vehicle routing. These are the usual starting points. **Read them
before citing any of them:**

- P. Shaw (1998): *Using constraint programming and local search methods
  to solve vehicle routing problems* (CP-98). The original LNS idea.
- G. Schrimpf, J. Schneider, H. Stamm-Wilbrandt, G. Dueck (2000):
  *Record breaking optimization results using the ruin and recreate
  principle*, Journal of Computational Physics.
- S. Ropke, D. Pisinger (2006): *An adaptive large neighborhood search
  heuristic for the pickup and delivery problem with time windows*,
  Transportation Science. The adaptive (ALNS) version.

## 9. Other options I considered, and why not

| Option | Why not chosen |
|---|---|
| Genetic algorithm | Crossing two plans breaks spacing everywhere; needs a lot of repair and tuning |
| Tabu search | Same small moves as SA, so the same weakness |
| Exact optimization (integer programming) | About 190,000 yes/no variables per bed, and the rules (groups, variation) are not linear; not solvable in this project |
| More SA iterations | Checked (section 7): it doubles SA's gain. Do this first, but it cannot add plants |

## 10. Question for Marco

"SA improves the plans more with more iterations (about 13 % instead of
5 %), so I will tune its length. But no SA setting can add plants: the
greedy capacity (about 150) stays fixed. I would like to test one extra
method, Large Neighbourhood Search with a growth step: rebuild a region of
the plan with the greedy method, and add one more plant whenever it fits.
Would that be a welcome addition, or should I keep it as future work?"
