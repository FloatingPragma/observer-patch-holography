# What should the other detectors report?

Apply the [calibration](forecast.py) to the sum ports on A
and to two pulse lengths on an equal-price colour dimer.
A single exposure fixes the neutral branch in [0,π/2].
The 4095th count resolves its slope. The measured branch
ends at a multiple of π, so the inverse sine runs backwards.
The square root of the runner-up to peak ratio gives the
neighbour overlap of the [two accepted spatial modes](../port_motion/ORDER.md).
The predicted input is the aligned sum centred at port zero.
The source test must check its departure from that subspace
with the partner retained.

| Wave | L, phase units per count | R, phase units per count |
| ---: | ---: | ---: |
| 0 | .00000125255 to .00000125328 | .00000125249 to .00000125321 |
| 2 | .00003432125 to .00003432198 | .00003432118 to .00003432191 |
| 5 | .00016024372 to .00016024448 | .00016024365 to .00016024441 |
| 8 | .00023370126 to .00023370204 | .00023370119 to .00023370197 |

The interval endpoints round out. Use the unrounded
predictions from the reader. These are predictions for the
lowest line with the selected angular channel. Compare the
frequency estimate and work with the prediction by interval
overlap, carrying the finite delay filter error through each
measurement. For the unspoiled guide, the local return after
8192 counts should be about .011439 at the origin and .006134
at the next holder. After 16384 counts the corresponding rates
are about .000517 and .007932. For each of the 64 local tests
use the [full prediction](forecast.py) with a fixed absolute
tolerance of .000002 plus counting uncertainty. This tolerance
is a decision threshold. A change of sign on one lane of both
bridges must miss at least one local prediction per side.

Use 2³⁸ simulated trials per setting. The number refers to
accepted inputs of that setting. Report conditional acceptance
separately. Compare the two controllers using independent copies.
Neither the charge clock nor the fee for loading enters the
forecast.
