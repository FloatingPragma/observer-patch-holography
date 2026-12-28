# How soon can observer 45 hear back from 66?

On bounded Level 202 opening 1500, source placement 11, observer 45 sends its eighth request to 66 at credit 1933. A fresh reply mark arrives at **1934** through neighbour 68. The first direct answer from 66 arrives at **1937**, carrying the replies to both the eighth and ninth requests. Funding 66's next service after it hears the eighth request brings the direct answer forward to **1934**. All three dates come from 45's own receipts. [Endpoint books and ticket matches](returns.json)

## 2a · What the two observers measure

The [original pulse experiment](../README.md) identifies the two consecutive requests for which placement 11 alone shortened the receipt interval at 66. Here 66 arms a distinct fresh reply bit upon each enrolled incoming ticket. Any subsequent paid message can carry it through the network. Observer 45 can recognize a reply through any neighbour or specifically await one sent directly by 66. Each receive advances its receipt clock one credit. A positive round trip therefore takes at least one such credit. On placement 11 the intervening payers for the four-credit direct return are 68, 26, 68 and 66. The nearer control, request seven, gets a marked answer in two credits through some neighbour on all sixteen preparations. [Preparation and controls](PLAN.md)

| Opening and eighth request | 45's credits to first direct reply | 66's credits from receipt to direct issue | 45's credits to first marked arrival by any route |
|---|---:|---:|---:|
| 1500, all eight placements, ordinary service | 2, 2, 2, 3, 2, **4**, 3, 3 | 2 each | 2, 2, 2, 2, 1, **1**, 1, 1 |
| 1501, same placements, ordinary service | 2 each | 2 each | 1 each |
| Either opening, independently funded response | 1 each | 0 each | 1 each |

Placements are ordered 2, 3, 6, 7, 10, 11, 14, 15. The original source reporter is disabled. In the funded arm the apparatus admits three extra units at 66 on the first committed receipt cut containing the chosen request. This supplies one turn through its three payment doors. Zero credits of waiting means 66 issues its reply before receiving its next payment. Rank eight and rank nine use separate repetitions. On all 32 repetitions the caller's next receipt is the direct reply. The apparatus supplies the units and the marker. The reference law determines the payers, tickets and both endpoints' clock readings.

For request nine on opening 1500, a marked answer reaches 45 in one credit on every placement. Only placements 11 and 15 produce a direct answer through clearance, after one and three credits respectively. On held opening 1501, placements 6, 7, 14 and 15 receive a marked direct answer in one credit. For the other four the archive ends without any marked ninth answer at 45. An observer can date each positive receipt. The clearance boundary is an experimenter's census limit.

## 2b · What the shared causal history establishes

Each returned ticket has the same sender, door, ordinal and payload in the two endpoint books. The order is request, receipt at 66, tagged issue and return to 45. Two direct replies can also be the same ticket. Copies of a response travelling through other neighbours can arrive sooner. Reversing the reply codes preserves all dates. Suppressing them preserves the entire paid route and erases the response marks.

Consider a reconstruction of the eighth direct round trip by a placement-specific range term plus a common correction for local handling time, `T(i,w) = D(i) + f(w)`. Here `w` counts 66's credits between receipt and reply, and `T` counts 45's credits between issue and return. At placements 11 and 2 the ordinary service takes two responder credits in each case and yields caller spans **4 and 2**. The funded service takes zero responder credits and yields **1 and 1**. The contrast `(4−1)−(2−1) = 2` cancels both proposed terms. If each predicted span can miss by at most ε caller credits, four errors must cover the two-credit contrast, so **ε ≥ ½**. This bound is sharp on all sixteen rank-eight comparisons. [Finite proof](ReturnContrast.lean) · [Attaining predictions](check.py)

The observations exclude this additive clock model at finer accuracy. Source-sensitive shared timing survives under ordinary direct service on the first opening. Its four-credit reading disappears with another admissible return protocol and on the held opening. The funded clock reading saturates at its one-credit resolution. OW-27 remains **Open**. A geometrical interpretation still needs an independent light or free-motion calibration and a source-to-range implication on these same observers.

## Reproduce

From this directory run `python3 -I -S -B check.py` to decode the returned books and the independent unmarked [probe archives](../../material_probe/README.md). Run `python3 -I -B acquire.py` to replay 80 native continuations, including both marker controls, with assertions against the archived routes and the pre-intervention prefixes. From the RER Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/entropy_volume/clock_decision/return_probe/ReturnContrast.lean`.
