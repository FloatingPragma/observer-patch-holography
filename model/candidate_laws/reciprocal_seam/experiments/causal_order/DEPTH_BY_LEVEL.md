# How causal depth grows with sphere level

These depth bounds were measured and audited for the frozen December 1 primary material preparation. They describe the original per-gateway order. The electric run records an additional flux and has its own signed material assays. [Current observations](../../RUNS.md)

In Reciprocal Seam `20261201-coupled-v2`, the longest chain in the primary material and enrollment records has at most **two causal links at every sphere level**. The Level 202 slice contains an interior witness attaining two. The full mathematical sphere has about **8.26 × 10¹²² observers**. Any full realization that preserves the witness attains the same maximum. This conclusion uses the local transition rule and applies without simulating the exterior. [Candidate specification](../../SPEC.md) · [Level 202 census and four-observer witness](level202_primary_results.json) · [Executable scaling model](depth_by_level.py)

## What counts as one link

Observers can identify the two agreed readings at an enrolled seam and the earlier event that supplied a changed home load. A direct causal link means the later comparison consumed the version written by that earlier event. The ancestor relation follows by chaining those links. Observers can recover many relations from a small number of direct links without recording a separate entry for every ancestor pair. The consensus paper requires evidence for the registers on which the specified observation genuinely depends. The primary comparison here includes the agreed sharp loads and enrollment. [Consensus paper, source-derived precedence](../../../../../../markdown/reality_as_consensus_protocol.md) · [Writer and value checks](level202_primary.py)

A strict enrolled repair reads a double and a vacancy and leaves two singles. At each endpoint, a later seam can read this single. Every further strict repair requires a double and a vacancy, and a quiet comparison leaves the material and enrollment unchanged. Its receipt is retained at its own seam and supplies no input to another primary comparison. Thus every primary material chain has the form **preparation → strict repair → later comparison**, or a subsequence of that form. Two strict repairs can supply one later comparison, but the repairs have disjoint endpoints and disjoint preparation ancestors. This also bounds any interval between comparable tips by three events. The registered terminal experiment can move stock, turn it and compare it on return. Its finite booking ends there, with no subsequent booking triggered by the detector outcome. [Native strict transition](../../coupled/coupled_run.cpp) · [Explicit interval counts](interval_census.json)

## Scale, branching and elapsed time

For a full level L sphere, let N = 20 × 4ᴸ and E = 3N/2. There are N preparations and E joint seam opportunities, each with two endpoint preparations in its past. Let R count individual endpoint reads supplied by an earlier strict repair. Each adds the supplying repair and the preparation at its other endpoint to the later seam's ancestors. The total number of distinct strictly comparable primary event pairs is **2E + 2R**. A strict repair has at most four later readers on a trivalent sphere. There are at most N/2 strict repairs. Consequently the sphere records at least **3N** and at most **7N** such pairs. The number of relations grows with the area even though their maximum depth stays fixed. [Model output by level](depth_by_level_results.json)

The unchanged kernel was run on four preparations at each of eight complete sphere levels. The 320-owner reference run reproduced its published row digest. In the table, an ordered comparison chain can switch observers at a common seam. The Book column measures precedence among services with overlapping reserved resources. The local clock has a separate calibrated detector. None of these counts alone supplies a duration in physical time. [All 32 replays](depth_sweep_results.json) · [Sweep implementation](depth_sweep.py) · [Clock and consensus measurements](../../FINDINGS.md)

| Domain | Native observers analyzed | Longest primary material chain, links | Longest succession of shared comparisons, events | Maximum Book depth |
|---|---:|---:|---:|---:|
| Level 1, complete | 80 | 1–2 | 8–11 | 33–45 |
| Level 2, complete | 320 | 2 | 10–14 | 39–56 |
| Level 5, complete | 20,480 | 2 | 13–16 | 54–67 |
| Level 8, complete | 1,310,720 | 2 | 16–18 | 63–72 |
| Level 202, buffered slice, one preparation | 10,761,544 | 2 | 19 | 74 |

![Observed material ancestry and succession across sphere levels](depth_by_level.png)

The buffered slice contained 26,897,833 primary events and 34,012,234 comparable event pairs. Of 460,538 strict repairs, 405,911 supplied a later comparison and 38,392 supplied all four adjacent readers available to them. In total, 857,484 later seams read an earlier write. At 12,344 seams, the observers compared material from two different earlier repairs. The 10,003,960 reporting observers are surrounded by 757,584 retained halo observers. The longest succession of 19 shared comparisons has a fully interior witness, with 20 distinct owners and one strict repair. Its full-sphere maximum remains undetermined. [Census and branching counts](level202_primary_results.json) · [Succession witness](level202_succession_results.json)

The unchanged rule also transmits sensitivity to a changed preparation. Reversing a double and a vacancy preserves total load. In an exhaustive test of 538,034 mutually enrolled opposite-load seams in wholly interior extreme-load components, seven reversals changed a settled home five native gateways away. For one of them, the observer at that distance read a single in place of a vacancy. Replaying the entire buffered kernel confirmed all six changed shared decisions, both changed settled home loads and identical enrollment, ballots and Book depths. This measures how a choice redirects which repairs happen in two preparations. Timing a signal along one observer history requires a same-run sequence of emissions and receptions. [Equal-load intervention and full native replay](level202_seam_flip_results.json) · [Single-site preparation control](level202_succession_ablation_results.json)

## A probabilistic model for comparison succession

An optional model assigns the owners a uniformly random permutation of distinct ranks. For a chain of enrolled comparisons through common endpoints, the larger ballot of each seam decreases along the chain except for runs with the same larger endpoint. Each such run contains at most three seams. If there are more than 3(k − 1) comparisons, there must be a strictly descending path of k distinct larger-ballot owners. Consecutive owners on that path are within two native gateways. Each owner has at most nine distinct neighbors at distances one and two combined. There are at most N × 9 × 8⁽ᵏ⁻²⁾ directed simple paths with k owners. Each has probability 1/k! of strictly decreasing. The union bound gives a tail estimate without assumptions on gateway enrollment.

At Level 202, k = 148 gives **Pr(more than 441 successive shared comparisons) ≤ 0.002065** in this uniform-rank model. This is a conservative upper tail for scheduling. The registered executable uses 64-bit address-derived ballots and buffered indices. A global uniform permutation on more than 10¹²² owners is an additional assumption, and the seeded release supplies no full-sphere scheduling distribution on that domain. The primary material bound holds with any valid service ordering. [Model and assumptions](depth_by_level.py) · [Producer priority and conflict footprint](../../coupled/coupled_run.cpp)

## A continuation tested on the same geometry

A separate experiment starts on the archived Level 202 primary cut and adds one local rule. A receiver holding a vacancy and its shared transfer receipt can exchange that vacancy with a held single on a mutually enrolled quiet seam. The local slot order selects the next eligible unvisited neighbor. Each visited owner remembers its entry seam and returns the vacancy when its eligible neighbors are exhausted. One initial grant authorizes the tour. On a component with n reachable singles it makes exactly n outward exchanges and n returns. Each exchange writes new loads at both ends. [Continuation rule and independent receipt decoder](level202_continuation.py)

In a radius-384 native patch of 221,761 observers, the median over 22,123 vacant sources was 160 transfers. The vacancy nearest the patch center produced 382. Selecting the source with greatest reach produced **3,072 consecutive transfers across 1,537 observers**, with **3,071 verified transfer-to-transfer links**. At a receiver 75 gateways away, the vacancy arrived on transfer 1,339. Undoing the first exchange while preserving the pending permission stopped the tour and left that receiver occupied. Each observer signed at most six transfers. The construction demonstrates a long distributed causal chain on the same wiring. Its added permission, visit memory and serial traversal define a new instrument. Recurrent individual timelines, branching and rejoining signals inside growing causal diamonds, and calibration of duration remain independent tests for a universe-scale reconstruction. [Measured continuation and control](level202_continuation_results.json) · [Complete transfer histories](level202_continuation_histories.json.gz)

A separate 320-observer experiment subsequently tested recurrent individual records with a local version requirement. It derives the consensus premises on the completed classical journals and includes independent native interventions on both branches of a reunion. [Schedule-independent observer histories](VERSIONED_REPAIR.md)

The calculator accepts any nonnegative sphere level. From this directory, for example,

```sh
python3 depth_by_level.py 2 8 13 202
python3 depth_by_level.py 202 --exchangeable-ballots
```
