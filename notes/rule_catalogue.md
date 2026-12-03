# Rule catalogue (RQ1): draft

Status: draft written by Claude in Tapas's voice, 2026-11-19.

**Before you use this, Tapas:**

- Every `[SOURCE]` marker is a *suggestion*. Read the source first, check
  that it really says this, and only then cite it. If it doesn't, find
  another one or write "modeling assumption".
- Rewrite each design reason in your own words after reading. Marco will
  ask you about these, so you need to understand them, not only copy them.
- Numbers come from the pilot run in `results/baseline` and
  `results/e3_*` (list C without Epilobium, 20 seeds).

Data base: list C, 17 taxa. Epilobium angustifolium 'Album' has no traits
at all, so the coverage below counts 17 taxa but at most 16 can have a
value.

---

## Overview

| # | Rule | Type | Trait | Taxa with data | Status in pilot |
|---|------|------|-------|----------------|-----------------|
| H1 | Plantable cell | Hard | Area mask | — | Always met |
| H2 | Edge clearance | Hard | Pflanzabstand von | 15 of 17 (+1 fallback) | Always met |
| H3 | Pair spacing | Hard | Pflanzabstand von | 15 of 17 (+1 fallback) | Always met; sets capacity |
| S1 | Grouping | Soft | Geselligkeitsstufe | 15 of 17 | Main term SA improves |
| S2 | Height structure | Soft | Blüten-Hoehe | 16 of 17 | Almost always met |
| S3 | Local flowering | Soft | Blütezeit von/bis | 16 of 17 | Floor set by the data |
| S4 | Structural plant spread | Soft | Functional type (report) | 17 of 17 | Always 0 |

(Rule numbers H1–H3 here are not the hypotheses H1–H3. In the report,
name them R1–R7 to avoid confusion.)

---

## H1. Plantable cell (hard)

1. **Name and type:** Plantable cell, hard constraint.
2. **Design reason:** A plant can only grow where there is soil. Paths,
   holes and other sealed surfaces cannot be planted, and a plant placed
   there would block the path.
3. **Source:** No literature needed. This is a definition of the area
   (Marco provided the areas as grids with masks).
4. **Trait used:** None. The area mask (True = plantable), 20 cm cells.
5. **Formula:** The centre cell (r, c) of every plant must satisfy
   `mask[r, c] = True`.
6. **Why hard:** A plant outside the bed is not a worse plan, it is an
   impossible plan.
7. **Parameters:** Cell size 0.2 m (Marco's suggestion). 0.1 m is tested
   in E3.
8. **Result:** Met in all 1,740 runs.

## H2. Edge clearance (hard)

1. **Name and type:** Edge clearance, hard constraint.
2. **Design reason:** A plant needs space around it to grow. If it stands
   too close to the edge, it grows over the path or the lawn and has to be
   cut back. Half the planting distance keeps each plant's own space
   inside the bed.
3. **Source:** Marco, email: the distance to the area edges can be half
   the Pflanzabstand. Cite as "supervisor decision", not as literature.
4. **Trait used:** Pflanzabstand von (lower value), 15 of 17 taxa.
   Fallback 50 cm for Cichorium intybus var. sativum (from var. intybus).
   Epilobium excluded in the pilot.
5. **Formula:** clearance(r, c) ≥ d_i / 2, where clearance is the
   Euclidean distance from the cell centre to the boundary of the
   plantable area (distance transform on the padded mask, minus half a
   cell).
6. **Why hard:** It defines where a plant can stand at all, like the
   spacing rule.
7. **Parameters:** d_i = lower Pflanzabstand value; the upper value is
   tested in E3.
8. **Result:** Met in all runs. Before a bug fix, plants could stick out
   10 cm; this is fixed and tested.

## H3. Pair spacing (hard)

1. **Name and type:** Minimum distance between two plants, hard
   constraint.
2. **Design reason:** Plants that stand too close compete for light, water
   and space. The weaker one is shaded out, and the planting loses its
   intended mix. Nurseries give a planting distance (Pflanzabstand) for
   each species for this reason.
3. **Source:** `[SOURCE]` The Pflanzabstand values come from the trait
   database. Ask Marco which database or catalogue they come from, and
   cite that. For the "competition" sentence, look for a horticulture or
   planting-design book that explains planting distance and read that
   part. Otherwise write it as a modeling assumption.
4. **Trait used:** Pflanzabstand von, 15 of 17 taxa (+ sativum fallback).
5. **Formula:** D_ij ≥ (d_i + d_j) / 2 for every pair i, j, where D_ij is
   the distance between the plant centres.
6. **Why hard:** Breaking it makes the plan physically wrong, not only
   less pretty. It also keeps the plant count realistic.
7. **Parameters:** Mean of the two distances (baseline). The stricter
   max(d_i, d_j) is tested in E3. It lowers capacity by about 25 % and
   makes SA's gain much larger.
8. **Result:** Met in all runs. This rule decides the capacity: 153 / 137
   / 137 plants instead of the target 500.

---

## S1. Grouping by sociability (soft)

1. **Name and type:** Grouping by sociability level, soft rule.
2. **Design reason:** In nature, some perennials grow alone, some in small
   groups and some in large drifts. Designers copy this, because plants
   placed in their natural group size look more natural and are easier to
   care for. A single plant of a group-forming species looks lost, and a
   big block of a solitary species looks artificial.
3. **Source:** `[SOURCE]` The Geselligkeitsstufen (I–V) come from the
   German classification of perennials by Lebensbereich (habitat). The
   standard work is Hansen & Stahl, *Die Stauden und ihre Lebensbereiche
   in Gärten und Grünanlagen* (Ulmer), also in English as *Perennials and
   Their Garden Habitats* (Cambridge University Press). This was one of the
   books removed from your proposal: read the chapter on sociability
   (Geselligkeit) before citing it, and ask Marco if the database uses it.
4. **Trait used:** Geselligkeitsstufe, 15 of 17 taxa (missing: var.
   sativum, Epilobium). Three taxa have two levels; all are kept.
5. **Formula:** Same-taxon plants closer than 1.5·d_i are connected. Each
   connected cluster has a size s. Its penalty is 0 if s is inside an
   allowed interval, else min(1, distance to the nearest interval / largest
   upper bound). E_group = mean over all clusters.
6. **Why soft:** A wrong group size makes the planting look less natural,
   but the bed still works.
7. **Parameters:** Intervals from the CSV text: I = 1–5, II = 3–10,
   III = 10–20 (the values in brackets are used as the maximum).
   Grouping radius 1.5·d_i: plants within one and a half planting
   distances look like one group. `[Not yet varied; planned for E3.]`
8. **Result:** The only term SA really improves (about 0.10 → 0.09).
   With grouping weight 0, SA's gain drops to 0.2 %.

## S2. Height structure (soft)

1. **Name and type:** Local height variation, soft rule.
2. **Design reason:** A good planting has layers: low plants form a base,
   and taller plants rise above them. If all plants nearby are the same
   height, the bed looks flat and the taller plants hide nothing and
   frame nothing.
3. **Source:** `[SOURCE]` The idea of layers (structural plants, companion
   plants and ground cover) is described in modern planting design books.
   Two good candidates are Rainer & West, *Planting in a Post-Wild World*
   (Timber Press, 2015), and Oudolf & Kingsbury, *Planting: A New
   Perspective* (Timber Press, 2013). Read the chapter on layers and
   structure, then cite the one that fits. These match the functional
   types in Marco's report (Gerüstbildner, Begleitart, Bodendecker).
4. **Trait used:** Flower height (Blüten-Hoehe_v and _b, mean of the two),
   16 of 17 taxa. Labelled "mm" in the CSV, but the values are cm (for
   example Lathyrus 40–120); confirm with Marco.
5. **Formula:** For each plant, take all plants within 1 m. CV = standard
   deviation / mean of their heights. Penalty = max(0, 1 − CV / 0.5).
   E_height = mean over plants with at least one neighbour.
6. **Why soft:** A flat bed is less attractive, but not wrong.
7. **Parameters:** Radius 1 m (about what you see at a glance). CV target
   0.5 (a CV of 0.5 or more counts as enough variation). `[Not yet varied;
   planned for E3.]`
8. **Result:** Almost always met (about 0.005), because list C mixes
   10–120 cm plants. With the stricter spacing rule it rises to about
   0.06, and then SA improves it a lot.

## S3. Local flowering coverage (soft)

1. **Name and type:** Flowers everywhere through the season, soft rule.
2. **Design reason:** The plant list was chosen to feed wild bees through
   the whole season. Bees forage over short distances, so it helps if
   flowers are available in every part of the bed in every month, not only
   in one corner in June. For people too, a bed that flowers somewhere all
   the time looks better.
3. **Source:** `[SOURCE]` Garbuzov & Ratnieks (2014) is already in your
   `.bib` (not cited). It is about how attractive garden plants are to
   bees; check whether it supports continuous flowering. Otherwise look
   for a paper on flowering continuity or foraging distances of wild
   bees. The upstream report (16 of 18 target bee taxa, oligolectic
   species) can be cited as the project context.
4. **Trait used:** Blütezeit von / bis, 16 of 17 taxa.
5. **Formula:** The area is split into fixed square blocks that hold about
   ten plants on average. Season = all months in which any listed taxon
   flowers (list C: April–October, 7 months). Block penalty = share of
   season months without a flowering plant. E_flower = mean over occupied
   blocks.
6. **Why soft:** It is a goal, and it is partly impossible: the list
   decides how many plants flower in April or October.
7. **Parameters:** About ten plants per block (block side
   = √(area · 10 / N), 1.8 m at N = 153). Whole season taken from the list.
8. **Result:** Stays at about 0.22 in every plan. Only Cardamine flowers in
   April and only Hieracium umbellatum in October, so most blocks must
   miss those months. This is a limit of the list, not of the placement.

## S4. Structural plant spread (soft)

1. **Name and type:** Even spread of structural plants, soft rule.
2. **Design reason:** Structural plants (Gerüstbildner) are the tall,
   long-lasting plants that give a bed its shape all year. If they all
   stand in one corner, the rest of the bed has no structure. They
   should be spread over the whole area.
3. **Source:** `[SOURCE]` Design reason: the same books as S2 (structure
   or "framework" layer). Measure: Clark & Evans (1954), already in your
   `.bib`. Read how R is defined (mean nearest-neighbour distance divided
   by the value expected for a random pattern) before citing it.
4. **Trait used:** Functional type from the upstream report: 4 taxa
   (Centaurea jacea, C. jacea 'Caramia', Cichorium intybus var. intybus,
   Hieracium umbellatum), about 8 % of plants.
5. **Formula:** R = mean nearest-neighbour distance of the structural
   plants / (0.5 · √(A / n)). Penalty = max(0, 1 − R).
6. **Why soft:** Clumped structure is a design weakness, not an error.
7. **Parameters:** A = plantable area, n = number of structural plants.
8. **Result:** Always 0, even in random-order plans. The spacing rule
   already keeps plants apart, so R ≥ 1 automatically. The rule as
   written only punishes clumping, which cannot happen. **Discuss with
   Marco:** penalize R below a target above 1 (for example 1.5), so that
   the rule rewards an even spread instead of only punishing clumps.

---

## Considered but not used

| Possible rule | Trait | Why not used |
|---|---|---|
| Leaf height layer | Blatt-Hoehe | Only 4 of 17 taxa have it |
| Growth vigour (strong spreaders apart) | Wuchsstärke | Only 3 of 17 taxa have it |
| Spreading habit adjusts spacing | Wuchsverhalten (horstig / ausläufertreibend) | 16 of 17 have it; possible future rule, but no clear distance value |
| Flower colour contrast between neighbours | Blütenfarbe, Blüten-Farbgruppe | 17 of 17 have it; optional in the proposal, but no agreed formula for "good" colour neighbours |
| Light and soil moisture zones | Lichtansprüche, Bodenfeuchte | The test areas have no sun/shade or wet/dry zones; ask Marco |
| Habitat grouping | Lebensbereich | Same as above: needs zones in the area |
| Global season length | Blütezeit | Fixed by the plant list, not by the placement; only reported |
| Front-low, back-tall | Flower height | Needs a viewing side; ask Marco |

---

## Reading list (read before citing)

1. Kirkpatrick, Gelatt & Vecchi (1983), Simulated Annealing: already
   cited in the proposal.
2. Merrell et al. (2011) and Yu et al. (2011), layout by energy terms:
   already cited.
3. Clark & Evans (1954): in `.bib`, needed for S4.
4. Garbuzov & Ratnieks (2014): in `.bib`, check for S3.
5. Hansen & Stahl, perennials and Lebensbereiche: suggested for S1.
6. Rainer & West (2015) or Oudolf & Kingsbury (2013): suggested for S2
   and S4.
7. The trait database or catalogue behind the CSV: ask Marco, for H3 and
   S1.
