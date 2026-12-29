# What sign can a receiver read on the first pulse?

Level Indexed Repair v0.1. The final law remains open. On the [retained target](../README.md) at 32676884, two receivers can read the target's **ternary sign** from a dated original. Their first readings agree even when a direct loading makes both answers wrong. A second method using three neighbours recovers the sign on every tested preparation, including direct loading. Both emissions carry zero under the same calibration. These observations distinguish reading a source from detecting charge transport.

## 2a · A dated first pulse

Use the [85-station calibration](../../../../../../charge/CLASSIFICATION.md) of the original comparison. T = 32676884 faces O = 32676887. The remaining neighbours are B = 32676891 and A = 32676979. For T the stock coefficient is one and the three door offsets are 0, 1, 2 in the order A, O, B. Each neighbour has zero stock coefficient. The signed representative takes values −1, 0, +1 modulo three. Opening labels, target choices, grants and permissions are supplied. Work and door panels run on separate copies at the named cuts.

T begins with three grants and its own label. The active donors pay T once each. During A's common alignment turn, V = 32676988 supplies one of A's three units through a payment. This brings a second label to T on the last incoming payment before emission. T seals a page with its own credit $j$. O starts with a third label. Before emission, Q = 32676874 pays B with a fourth. When T pays O then B, each receiver keeps T's original. The delivered mask on both payments is the same at all three signs. O reads T on its first credit and B on its second. Neither needs the other's report.

| Active donors | Credit on T's page | Work at T before emission | Measured sign before and after each issue |
| --- | ---: | ---: | ---: |
| Neither | 1 | 4 | −1 |
| B | 2 | 5 | 0 |
| A and B | 3 | 6 | +1 |

Each receiver predicts the signed representative of $1+j$. The first term is T's calibrated door offset. Three silent grants contribute zero modulo three. Each incoming payment adds one. Each of the two issues consumes one unit while the offset advances by one modulo three. Thus the sign stays at T. As a control, move three additional grants from a spectator to T. The work increases by three and the sign and date predictions still agree. On complete labellings, the recipients at 32676882 and 32676894 also hold T's original after free clearance.

**Where agreement fails as a test of truth.** Keep both donors inactive and supply the corresponding work directly to T. Its date is now one in every preparation. The receivers read −1 in all three. The complete 85 door responses at each cut and the work reading at T agree with the corresponding donor-fed preparation. A first date does not determine the silent funding.

There are 240 cases across two priorities, three signs, two release orders, four funding programmes and five label placements. Of these, 108 donor-fed cases with all four labels give two correct reports. Among 36 direct cases with all four labels, the two reports agree but miss 24 times. In the 96 remaining cases one receiver lacks the third label it needs and seals its own page. The reader abstains there. [Reason for the third label](../../../../../prong_bearings/catchers/incidence/README.md)

## 2b · Recovering a reading from the outside

Take a positive opening holding, three distinct working neighbours, funding closed until clearance and a registered cyclic order of the three contacts. Let $a_i$ count what neighbour $i$ pays the target and $b_i$ what it receives from the target. Each tally is local to that neighbour. The last unit cannot leave. At clearance there is exactly one. Thus the target started with

$$
n=1+\sum_i (b_i-a_i).
$$

For the mounted target start the tally at the first emission. O and B count their received emissions. A counts from its first receipt from T. In all 240 cases the first three issues go to O, B and A without an intervening return to T. No earlier preparation payment enters these tallies. The neighbours know that O is first on this apparatus. Their reconstruction of $n$ and the offset gives the sign at **all 720 cuts** tested by T's work price and the independent door comparison. Each cut belongs to one of 240 histories.

**Remove the known first door.** Write $\sum b_i=3k+r$. If $r=1$, the sole neighbour with $k+1$ receipts was first. If $r=2$, the door after the unique neighbour with $k$ receipts was first. If $r=0$, a single extra grant at clearance lets T pay its next door. A whole number of turns has passed, so that door was first. All inferences use neighbour journals. T's own records are disclosed for scoring.

One question can be necessary. Put four units at T, nothing elsewhere and no page or special clock reports. T pays all three neighbours once before any can issue. Changing the first door leaves every other compact journal unchanged and permits all three opening signs. The next payment distinguishes the three. This lower bound concerns the number of paid follow-ups in this class. It does not cover observers given T's initial door. Empty openings and payments to inaccessible collectors also fall outside the reconstruction.

**Free Level 202 check.** Vary the positive work from one to nine and the three possible first doors independently at T and its three occupied neighbours. Under each priority the counts alone read the first door on 452 of 729 openings. For the other 277 the extra payment resolves the door. As a control, group all 729 cases by the exact compact journals at **every station except T**. There are 404 classes with one sign, 44 with two and 25 with three. The ambiguous classes contain 241 openings per priority. The two counts of unresolved openings answer different questions. One uses only the three totals in each direction and the other uses the full exterior words within the tested preparation list.

## Complete spheres

On fresh complete spheres hide each eligible station in turn. Use the same settled run for every prediction. Grant a single unit to each station with an unresolved first door on a common continuation and permit exactly one issue each. The order of these questions cannot turn another station's door. Run the continuation to settlement. Reverse the traversal and permitted order and repeat. Compare each forecast with the original opening entry only after the forecast is fixed.

| Level | Eligible per opening | Questions on default opening | Questions on varied opening |
| ---: | ---: | ---: | ---: |
| 0 | 32 | 16 | 16 |
| 1 | 152 | 68 | 48 |
| 2 | 632 | 209 | 221 |
| 3 | 2,520 | 827 | 806 |

All **6,672** work and door predictions agree. There are 4,461 passive determinations and 2,211 additional payments. These are correlated readings on eight histories. The default opening uses seed 1477, placement 1 and four units per working station. The second draws positive work from one to seven with seed 9071 plus the level. The [run fingerprints](whole.json) for the first two default levels agree with the [release register](../../../../../../../../fixtures/release.json), SHA-256 `89358d2e45c8dd943cb9544033de62b2af7705558fbf39ab04aa9637e37277e9`. The Level 202 sign calibration stays on its own apparatus.

## Reproduce

Run `python3 -IBS read.py` here for the [archived comparison](read.py). It rebuilds the pages from the two ends of each contact and checks all reported signs using the [neighbour decoder](decode.py). For the native replay use `python3 -IB` with [acquire.py](acquire.py), [outside.py](outside.py) and [whole.py](whole.py). The Level 202 archives use physical collars five and nine with opposing traversal orders. The small-sphere runs compare the original journal at every eligible address. [Preparation and failed predictions](PLAN.md)
