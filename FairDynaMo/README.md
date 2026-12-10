# Fair DynaMo (prototype)

A first prototype of DynaMo (Zhuang, Chang, Li, TKDE 2021) extended with group
modularity and diversity from Gkartzios, Pitoura and Tsaparas (WWW'25,
ICDM'25 / KAIS). It follows the design notes in "DynaMo analysis and a first
sketch of fair DynaMo".

## Layout

| File | What it does |
|---|---|
| `fairdynamo/terms.py` | Every metric as one bilinear modularity term. KAIS null model (Q_g, Q_div, Q_g^div) and WWW'25 null model (Q^R, Q^B, D^RB). |
| `fairdynamo/state.py` | Graph, attributes, partition and per-community statistics (alpha, beta) for all terms, updated incrementally. Exact merge and insert gains. |
| `fairdynamo/objectives.py` | Variants: `plain`, `group` (Q + λ min_g Q_g), `fair` (Q − λ(max_g Q_g − min_g Q_g)), `div` (Q + λ Q_div), `grdiv` (Q + λ min_g Q_g^div), and WWW-style constrained ones (`c-fair`, `c-group`, `c-term`). |
| `fairdynamo/louvain.py` | Multi-term Louvain that starts from any partition. Gains are exact for non-linear objectives because global term totals are tracked. |
| `fairdynamo/dynamo.py` | `FairDynaMo`: typed changes, exact fair merge gain, fair VA seeding, Level 2 fairness events, rebuild of flagged communities, GS drift and refinement restarts, lifecycle events with fairness deltas. `FairDynaMo.plain(...)` is the DynaMo baseline. |
| `fairdynamo/generator.py` | Attributed SBM and a dynamic stream with churn, arrivals, departures, attribute flips, a planted "minority exodus" and a planted merge. |
| `experiments.py` | Static Louvain vs DynaMo vs static fair Louvain vs FairDynaMo. |
| `tests/` | 23 tests (see below). |

## How a batch is processed

1. Each change is typed by the groups of its endpoints: `ICEA-same(g)`, `ICEA-cross`, `CCEA-*`, `ICED-*`, `CCED-*`, `VA(g)`, `VD(g)`, plus `AC(g->h)` (attribute change) and `GS(term)` (edge-share drift). Statistics are updated in place.
2. DynaMo rules build the intermediate partition: ICEA seeds {i, j} and dissolves c_i; ICED dissolves c_i and the communities of all neighbours of i and j (as in the released Java code); CCED keeps everything (Prop 6); VD dissolves c_i and its neighbour communities.
3. New rules:
   * **CCEA** merges c_i and c_j only if the exact objective gain of the merge, computed from the updated statistics, is positive. A merge with ΔQ ≤ 0 is counted as a *fair merge*.
   * **VA** seeds the new vertex with its heaviest neighbour inside the neighbour community of largest objective gain (Prop 8 analogue).
   * **AC** dissolves c(u) and, by default, its neighbour communities. Plain DynaMo ignores AC.
   * **Level 2 events** on touched communities: `flip` (disadvantaged group changes), `breach` (|u(c)|/|Q(c)| rises above τ), `marginalization` (a present group's Q_g(c) becomes negative), `diversity_loss` (Q_div(c) drops below τ_D), `group_exit`. Communities with an event in `rebuild_on` are dissolved and rebuilt.
   * **GS**: if any group's edge share m_X/m moved more than `gs_tau` since the last restart, the whole partition is recomputed.
4. Fair Louvain runs from the intermediate partition.
5. Refinement restarts from scratch when Q falls below `refine_q` × the last restart's Q, or the fairness ratio falls below `refine_f`, and keeps the better of the two.
6. Lifecycle events (birth, death, grow, shrink, merge, split) are matched by overlap and reported with their change in Q, Q_g and Q_div.

## Run

```
pip install networkx numpy scikit-learn pandas pytest
python -m pytest -q tests
python experiments.py --seeds 3 --out results/binary_lam1.md
python experiments.py --seeds 3 --multi --variants fair,group,grdiv --out results/multi_lam1.md
```

## What the tests check

* KAIS terms equal Tr(SᵀB_X S)/2m computed with dense matrices (binary and 3 groups); plain Q equals `networkx` modularity.
* WWW terms equal the repo's own `Algorithms/modularityFairness.modularityFairnessMetric`.
* Incremental statistics equal a rebuild after 300 random edge, weight, attribute and vertex changes.
* Merge and insert gains are exact for every objective; Louvain's tracked totals are exact.
* The fair objective does not increase the gap; DynaMo steps keep statistics consistent; AC is detected; a fair merge happens with `div` where plain DynaMo keeps the communities apart.

## Known limitations

* Pure Python on networkx; meant for graphs of a few thousand nodes.
* DynaMo's ICED rule dissolves many communities, so 60–75% of vertices are reset per batch on the test graphs and the speed-up over a static rerun is small there.
* The `fair` (gap) objective can level down: it lowers the advantaged group's Q_g rather than raising the other one. `group` and `div` with λ = 1 barely change the partition on these SBMs.
* Thresholds (`breach_tau`, `div_tau`, `gs_tau`, `refine_q`) are untuned defaults.
* Propositions 1–8 are not yet proved for the fair objectives; the rules are their natural analogues.
