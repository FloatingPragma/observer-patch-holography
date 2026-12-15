# What does the scale read when the controller moves with the charge?

**L and R resolve about 1.253 millionths of a phase unit per
matched count above parked storage.** Five angular routes and
five copies of each bridge carry the same positive exchange
price on a degree-three graph. Their common factor follows
from the wiring. A change of bridge sign keeps the rest
reading and breaks all six reserved travelling comparisons.

The same clocks exclude a common speed in the square-root
dispersion test below at every nonnegative rest offset. The
readings distinguish a charged mode of this apparatus. Its
excess cost depends on the controller and the storage choice.
The experiment supplies no physical electron mass.

[Preparation and tests](PLAN.md) · [Prediction](PREDICTION.md) ·
[Graph and minimum](SPECTRUM.md) · [Work and counting bounds](BILLS.md) ·
[Algebra in Lean](Reading.lean)

## Which records agree?

L and R each receive an arm of the [compensated emission](../fixed_flight/training.py)
on separate copies at source drop 18. They match source,
emission and selection flags, side, launch, release, terminal
count and detector. Count the continuing records of each
receiver starting at release. The moving hand is an additional
detector address. Its position says nothing about elapsed time.

A neutral colour dimer and twelve sum-port readings at release
give the forecast. Each receiver measures the work by resolving
the two kinds of links on fresh copies. Another copy interferes
with a charge on the bypass after 65,536 counts. All three
columns below use **millionths of a phase unit per count**
with outward rounding. The intervals include sampling error.
The clock and work columns allow for unresolved delay lines.

| Receiver | Predicted | Work above storage | Clock above storage |
| --- | ---: | ---: | ---: |
| L | 1.25255 to 1.25328 | 1.2267 to 1.2693 | 1.25270 to 1.25314 |
| R | 1.25249 to 1.25321 | 1.2288 to 1.2714 | 1.25273 to 1.25316 |

At wave indices 2, 5 and 8 the respective readings are near
34.32, 160.24 and 233.70 in the same units. The measured
clock and work intervals intersect the predictions jointly
on both sides. A localized launch gives 64 reserved rates,
sixteen positions at two stops on each side. All agree at
the [specified resolution](PREDICTION.md). Reversing one
lane of each bridge reduces their coefficient from five to
three. All travelling lines miss and 36 local rates miss.
This alternative retains the charge alphabet, wiring and
angular symmetry of the compressed comparison.

## Which identification fails?

Write Δ for the increase over the rest clock and
u = 4 sin²(π k/16) for the squared chord of the launch.
The shifts increase with u. The [clock readings](readout.py)
give the following intervals for Δ/u, in millionths.

| k | Envelope over L and R |
| ---: | ---: |
| 2 | 56.42 to 56.48 |
| 5 | 57.48 to 57.50 |
| 8 | 58.10 to 58.12 |

If the three waves satisfied (m + Δ)² = m² + v² u,
then v² = (Δ/u)(2m + Δ). Both factors increase strictly for
any m ≥ 0. [The ordered-ring proof](Reading.lean) rules out
one v even if the whole apparatus has an unknown common price.
The [spectrum](SPECTRUM.md) independently predicts increasing
slopes. This test concerns these three chords on this guide.
It leaves other momentum readers and smaller wave numbers
undecided.

## What reached the next holder?

Use a localized launch and A one spacing onward at count 8192,
with hand and address zero. On each accepted filter output the
probability of that arrival is about .006134. The
[terminal readers](terminal.py) use fresh copies at that stop.

* An exterior colour compares an empty path, a path carrying
  one colour and the collected charge. On a field f the
  [three-link probe](../balanced_tip/charge.py) gives a
  difference phase affine in f. The slope is the measured
  colour increment. L reads −3.0015 to −2.9986 thirds and R
  reads 2.9986 to 3.0015. The probe acts on admitted packets.
* The two orders of perpendicular half turns feed the
  difference port. Repeating the paired operation feeds that
  same port against idle. Repeating a direct third half turn
  feeds the sum. The two routes give the same bearing permutation
  and different return phases. The distinction depends on the
  allowed operations. A unique physical spin assignment does
  not follow.
* Two independent admitted packets exchange all 24 corresponding
  outputs via a spare. On all 576 input pairs the
  [vacancy paths](../port_crossings/TREE.md) give the transposition
  with sign −1. Repeating a single junction axis gives +1.
  For reduced input ρ, interfering the exchange with idle gives
  sum probability (1 ± tr ρ²)/2. The calculation retains the
  partner before tracing. The two comparisons put over ten
  million simulated coincidences into opposite ports. Every
  missing arrival stays in the third bin.

## Reproduce the records

From the repository root run

```sh
python -B -m model.candidate_laws.reciprocal_seam_v4.research.moving_hand
python -B -W error -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/moving_hand
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/moving_hand/Reading.lean
```

The [replay](replay.py) emits the source flags, raw totals,
rejected work, phase and arrival comparisons and competing
orders. The law uses continuous overlapping exchanges on a
supplied graph. The [registered schedule](../../SPEC.md)
agrees on the neutral dimer and differs on overlapping links.
No transfer of the v4 scorecard, sphere observations, calibrated
laboratory scale or OpenWave result follows.
