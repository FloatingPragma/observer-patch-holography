# One journal, two ways to group the same purchases

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The [square-root proposal](README.md) can price isolated exposures. It cannot price **every consecutive pair** in a new history. Even an observer who knows all the cuts and the entire future cannot assign consistent dates. A second experiment rules out a wider family of clocks if the observers also use one stationary spherical calibration across these pairs.

[First plan](WINDOW_PLAN.md) · [Second plan](FIXED_PLAN.md) · [First archive](windows.json.gz) · [Second archive](fixed.json.gz) · [Native service](acquire_windows.py) · [Replay](windows.py)

## What was measured

Each letter buys 520 units in one batch. Clear before the next letter. A **pair** always costs 1,040. Start with the four original command and priority choices after clearance. Count each observer's own incoming payments.

| Letter | Buy at 3 | At 21 | At 10 | Receipts at 19 | At 40 | At 38 |
|---|---:|---:|---:|---:|---:|---:|
| A | 52 | 0 | 468 | 54 | 102 | 135 |
| B | 468 | 0 | 52 | 102 | 54 | 99 |
| P | 156 | 0 | 364 | 66 | 90 | 126 |
| Q | 316 | 48 | 156 | 90 | 66 | 126 |

Run AABB and ABAB 41 times each on separate copies. On a new copy run PPQQ 201 times. Both worker traversals agree at all 4,528 clearances. Every letter restores all eight doors and balances. The archive stores each distinct group of eight signed books once per start and gives the full ordered list of indices into that table. The reader checks each table against the payment rule. Preparations were chosen with the replica. The native service checked the repetitions.

**Can they find the cuts?** Yes, given the start and the relevant alphabet. Use the [single payer bit](CUTS.md) for each receipt at 8 or 23. On the A/B alphabet the first 48 bits identify the letter at either station. On P/Q it takes two bits at 8 and five at 23. In each case one fewer can leave both answers possible. Each letter determines how many more receipts to consume before starting the next one. Each witness independently decodes the whole stream and predicts both endpoints' cuts by ordinal. No observer reads a global clock. Marking a boundary may assign a cost to waiting, but use the same event and date wherever that boundary occurs.

## A finite contradiction on one clock

At 19 take the first 40 periods of AABB and the beginning of the next one. At 40 start two letters later with BBAA. Write L for the letter giving 54 receipts there and H for the other. Pair the intervals from the first cut, then again from one letter later.

| Grouping | Pairs repeated 40 times | Counts per pair |
|---|---|---|
| Original | LL, HH | 108, 204 |
| Displaced | LH, HL | 156, 156 |

All interior time cancels in the difference of the two sums. The displaced sum adds one last L and loses the first L. Its excess must be smaller than the duration of the final LL containing that last L. Divide out the station gain. Allow each square-root duration to have independent relative error at most e. A necessary condition is
$$
80\sqrt{156}(1-e)<(41\sqrt{108}+40\sqrt{204})(1+e).
$$
It fails even at **e = 0.09%**. This does not require identical elapsed times for the individual L intervals, a local memory bound, a second observer's rate, positive flight costs or a gravitational model. On ABAB every pair instead has 156 receipts. Equal half durations $\sqrt{156}/2$ work. The two schedules even have identical complete signed words at each endpoint when stripped of boundaries. The relay histories distinguish them.

## What if every observer chooses a different formula?

Take the PPQQ history. On **each named book** allow an arbitrary positive duration function of the receipt count of a pair. Require consistent dates on that book and, for each pair, the [stationary comparison](README.md#a-test-of-the-clocks) at fixed radii and common cosmological term. Mass and common duration can vary between pairs. That comparison requires rank at most two for the squared durations because its columns lie in the span of the vectors with components $1-\lambda r_i^2$ and $1/r_i$.

Normalize each station to its smaller pure count duration at the ends and to its only duration at 38. Suppose the price of 180 receipts exceeds that of 132 at both ends. Let u and v denote the respective duration ratios. The readings needed are

| Station | PP | PQ or QP | QQ |
|---|---:|---:|---:|
| 19 | 1 | m | u |
| 40 | v | n | 1 |
| 38 | 1 | 1 | 1 |

By the same shifted grouping of 200 periods,
$$
2m<1+u+1/200,\qquad 2n<1+v+1/200.
$$
The two pure columns are independent after squaring. The rank condition therefore forces
$$
wm^2+zn^2=1,\qquad w=\frac{v^2-1}{u^2v^2-1},\qquad z=\frac{u^2-1}{u^2v^2-1}.
$$
Indeed $w+zv^2=wu^2+z=1$. If both ratios reach 1.147, then $(1+x+1/200)^2<2(1+x^2)$ for $x=u,v$, by substitution at 1.147 and a positive derivative of the difference thereafter. Substitution gives $wm^2+zn^2<1$, a contradiction.

**At least one ratio must fall below 1.147.** Square-root pricing requires both equal to $\sqrt{15/11}>1.147$. With the same conversion up to fixed gains at 19 and 40, the full rate contrast must be below $1.147^2=1.315609$, against the earlier $15/11$. On arbitrarily many repetitions with fixed prices the same argument takes $1/200$ to zero. Both ratios cannot even exceed one strictly. If only one varies, the fixed third count no longer supplies this contradiction.

**Asymmetric control.** The contrast alone does not fail these two finite tests. Set $v=1.001$ and $u=(15/11)/v$. Multiply the midpoint of the two pure columns at the endpoints by the factor making its squared weighted norm one. This factor lies between 1 and 1.0001. Starting the first half at duration 1/2, assign each next half the target pair duration minus the preceding half. These answers are positive for all 804 halves at each endpoint. The reader checks both endpoints of the factor interval since each answer is affine in the factor. Use 1/2 for every half at 38. This control passes additivity and rank only. It supplies neither a fit of all causal paths nor physical radii.

## Consequence for the gravity tests

The two adjacent P purchases buy 312 units on the left, and the two Q purchases buy 728. The timing, donor placement and grouping differ from the [original joint purchases](FRONTS.md). The results above rule out transferring that clock prescription indiscriminately. They leave the earlier branch testable on its own preparations. A time rule sensitive to the preparation history can evade the count-only premise. A varying source within a pair can invalidate stationarity. A clock defined only for a single designated partition must say what physical record selects that partition.

On the original exposures, [repeated message delays](LATENCY.md), [possible light returns](PILOT.md) and [energy in the source intervals](BOUNDARY.md) give independent ways to challenge the remaining hypotheses. Receipt numbers alone do not establish any of those physical calibrations.

Run **python3 -IBS windows.py** here for the offline replay. In the repository environment run **python -B acquire_windows.py** and **python -B acquire_windows.py --fixed** to check the native acquisitions.
