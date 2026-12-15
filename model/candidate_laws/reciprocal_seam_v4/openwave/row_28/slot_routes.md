# How can the six homes permute the three neutral slots?

**The preparation can implement every permutation. The free contacts distinguish the slots.** Averaging over [the six settings](slot_weights.md) requires a supplied choice on fresh copies.

## 2a · What changes at release?

Use the [duration experiment](../row_26/member_duration.md) on Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In catalogue order 0…5 the homes are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945 and 1359203430. These are simulated follow-ups with two uppers and one vacancy among 0,2,3. Hold the three lowers and exterior fixed at release in each field panel.

The path 1–0–2–4–5–3 admits only identity and reversal. Reversal preserves the two matching sets but exchanges the neutral and lower sets. Even before using priorities, no nonidentity path symmetry permutes the three neutral slots among themselves.

Use [booked whole exchanges](../../SPEC.md#the-local-comparison) before the first free visit. Write **a** for 02, **b** for 24 and 35 in parallel, **c** for 45. Read the strings from left to right. The destination column follows the original stocks at 0,2,3 in that order.

| Destinations | Bookings | Whole exchanges | Parallel rounds |
|---|---|---:|---:|
| 0,2,3 | idle | 0 | 0 |
| 2,0,3 | a | 1 | 1 |
| 0,3,2 | bcb | 5 | 3 |
| 2,3,0 | bcba | 6 | 4 |
| 3,0,2 | abcb | 6 | 4 |
| 3,2,0 | abcba | 7 | 5 |

Each route restores all three other stocks individually. Both columns give minima for a fixed route working on every placement using only these adjacent whole swaps. The [check](test_slot_routes.py) searches all 120 ordered triples of distinct positions by breadth first search, once with single edges and once with every disjoint matching. Even allowing the other stocks to reorder gives the same lower bounds.

**Temporary electric cost.** In order 02,45,01,24,35 the initial outward readings are (f,f,−f,−f,−f). In bcb the first b shifts the last two by −3, c exchanges two neutrals and the last b restores both links. Every vacancy alternative gives identical electric records at each stage. The peak excess in ΣE²/108 is 1/6 for f=0 and 1/18 for f=−1. Restoration leaves zero excess. These are electric terms only. The apparatus work and time are separate.

This peak is minimal for any such route moving slot 3. Each changed link shifts by a nonzero multiple of three, raising its square by at least 9 or 3 in the two panels. With at most one link changed, only an initially unlike pair can have changed charges, since all stocks have charge 0 or −3. Thus 45 remains at its original flux and cannot have two neutrals at its ends. Passing a neutral through 45 would then change its flux. Every route taking the neutral at 3 past this cut must therefore have at least two links changed at some round boundary.

## Which readings break the symmetry?

Count elapsed records from release after all bookings. Use no intermediate label readings. Match the intact reference, field panel and timing, and include every launch. The first sweep excess in radians per matched count is (π/8,π/8,0). The [delayed excesses](../row_26/member_duration.json) separate all three placements by more than .0108 within either panel. Independently, home 4 counts a lower after four continuing writes, including waits.

| Field | Vacancy at 0 | At 2 | At 3 |
|---|---:|---:|---:|
| 0 | .357137 | .351249 | .387114 |
| −1 | .356898 | .355397 | .376005 |

An absolute error of .0007 per lower frequency would resolve every pair in both panels. This is a precision requirement. A setting average can remove these directional differences in the mean. No physical clock or geometric gain follows from the ability to stage it.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_slot_routes"
~~~
