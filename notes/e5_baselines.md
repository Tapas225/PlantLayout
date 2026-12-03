# E5: rule-based greedy vs. planting practice and a VARPOD-style start

*Built and run 2026-11-21 (session 8). Separate pipeline, like LNS: it
reads a finished run and changes nothing in the main results.*

## Why

Two questions a reader of the report will ask:
1. Is the algorithm better than what gardeners do today?
2. Is it better than a published placement method?

## The three starts (each with and without SA)

| Start | Plant order | Cell choice | Source |
|---|---|---|---|
| **Practice** | structural plants first, then random | uniformly random allowed cell, no scoring | Veitshöchheimer Staudenmischpflanzungen (LWG Bayern): random principle, Gerüstbildner first |
| **VARPOD-style** | biggest planting distance first | random allowed cell, weighted by the rule score: w = exp(−(E − E_min)/s), s = std of the candidate scores | AlphaGarden, Presten et al., arXiv:2111.06014 (section V). VARPOD weights by a companionship score; our data has none, so **our** rule score is used. Say "VARPOD-inspired" in the report. |
| **Greedy** (ours) | most constrained first | best-scoring allowed cell | this project |

All three obey the same hard rules. Like VARPOD, a failed try is repeated
with a new sub-seed, up to 50 tries.

## Design

- **Part A, capacity N** (153 / 137 / 137): how many plants each start
  places in one try, and whether all N fit within 50 tries.
- **Part B, supplied list** (97 plants, where all starts fit): rule score
  of the start, and after SA with the **same 20,000 iterations** for every
  start. 20 seeds per bed. One-sided Wilcoxon, Holm over 12 tests,
  bootstrap 95 % CI, rank-biserial effect size.

## Results (list C, 20 seeds, 0 violations)

**Part A: the practice start does not reach the capacity.** In 0 of 20
seeds did random placement fit all plants, even with 50 tries. It places
about 144 of 153, 128 of 137 and 129 of 137 plants (about 6 % fewer).
VARPOD-style and greedy place all N plants in the first try.

**Part B, start alone: greedy is much better.**

| Bed | Greedy better than practice | Greedy better than VARPOD-style |
|---|---|---|
| Rectangle | 39 % (37.5–42.9) | 24 % (19.8–28.6) |
| Path | 42 % (39.8–42.6) | 23 % (21.1–27.5) |
| Hole | 43 % (40.0–46.8) | 28 % (23.9–31.8) |

In 100 % of seeds, p (Holm) < 0.0001, large effects.

**Part B, after SA: the gap mostly closes.**

| Bed | Greedy+SA vs practice+SA | Greedy+SA vs VARPOD+SA |
|---|---|---|
| Rectangle | 4.2 %, not significant (p Holm 0.09) | −3.6 %, not significant (VARPOD+SA slightly better) |
| Path | **6.3 %, significant** (p Holm 0.0002) | 1.6 %, not significant |
| Hole | **8.6 %, significant** (p Holm 0.003) | 3.1 %, not significant |

## What it means (for the report)

1. **The greedy is a much better construction method** than practice and
   than a VARPOD-style start: 23–43 % lower score, every seed.
2. **Random placement wastes space.** Practice-style random mixing cannot
   fit the capacity N at all. That supports the greedy for RQ2.
3. **SA does most of the work when it has time.** After 20,000 SA
   iterations a VARPOD-style start is as good as the greedy start (no
   significant difference). A purely random start stays worse in 2 of 3
   beds. So the greedy start matters most when SA time is short or zero.
4. **Honest reading:** the greedy start gives SA no clear advantage over a
   good randomized start. One possible reason: the greedy plan is already
   a deep local optimum that SA with 20,000 steps cannot leave, while a
   more random start leaves SA more room. With the longer SA from the
   pilot (100,000) this could change: test it again after Marco decides
   the SA length.

## How to run

    python -m src.baseline_experiment                  # 20 seeds, about 8 min
    python -m src.baseline_experiment --seeds 3        # quick check
    python -m src.baseline_experiment --sa-iterations 100000 --out results/e5_baselines_100k
    python -m src.baseline_experiment --baseline results/other --out results/e5_other   # other data

Output: `results/e5_baselines/` with `e5.md`, `records_capacity.csv`,
`records_quality.csv`, `figures/e5_scores.png`, `figures/e5_maps_<bed>.png`.

Code: `src/baselines.py` (the two starts), `src/baseline_experiment.py`
(runner, tests, figures). Tests: `tests/test_baselines.py`.

## Questions for Marco

- Is the practice baseline (Veitshöchheim mixing) a fair stand-in for
  "how it is done today"?
- Can the VARPOD-style start be in the report as "inspired by", given
  that our weights replace their companionship score?
