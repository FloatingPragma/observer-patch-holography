# What changes when a second charged pair forms?

**An ordinary birth changes a second pair's later charge comparison, with no
material operation between formation and detection.** For the sender at 10
and the receiver at 1, leaving 25 unread, the timed difference of moved
outcomes is positive at .07891 and negative at .07991 per record. The
independent electrical calibration predicts the crossing at .079410.
All six directions have a reversal. One constant phase increment per
integrated electric signal, 1/18, explains them all.

[Question and prior information](DESIGN.md) · [Follow-up](CROSS_DESIGN.md) ·
[Native records](records.json) · [Results](comparison.json) ·
[Derivation](PROOF.md) · [Finite implications](Release.lean)

## What the observers can agree on

At the three strict births on a complete Level 1 sphere, 1 and 3,
10 and 11, and 25 and 66 can each ask which end carries the negative
charge. The alternative placements launch different electrical signals.
On the receiving pair make a different comparison. After a free wait,
ask how often a coherent return recovers the original blank, leaves the
moved word, or leaves the other word. Count all three answers. Reading
the address first erases this interference.

Each experiment uses a fresh copy. The terminal instrument sets a quarter
turn on the charged alternative and implements the declared c1 return.
The sender's location label can be read at the end. The third pair stays
unread. Keep both private coins. The change in the receiver's probability
of the moved outcome between the two sender results is a signed signal
at each wait. For a scale comparison sum it over waits n from 0 to 1024
with weight exp(−sn). Larger s gives less weight to long waits. The sum
is a response, not itself a probability. The times are matched counts
on continuing observer records under c3 and c6. No ratio of electric to
material exposure enters the free wait.

| Sender → receiver | Response at .045 | At .095 | Zero from charged lines alone | Zero with radiation | Observed zero |
|---|---:|---:|---:|---:|---:|
| 10 → 1 | +.13076 | −.02241 | .075907 | .079410 | .079410 |
| 25 → 1 | +.08317 | −.00798 | .075762 | .084479 | .084479 |
| 1 → 10 | +.11024 | −.05448 | .061837 | .063691 | .063691 |
| 25 → 10 | −.09700 | +.04034 | .061754 | .065377 | .065377 |
| 1 → 25 | +.06568 | −.03176 | .058987 | .062809 | .062809 |
| 10 → 25 | −.09067 | +.04669 | .059085 | .062245 | .062245 |

The charged lines alone give the coarse signs but miss every bracket
of width .001 centred on the full prediction. The short transverse
pulse matters. The directions and fine brackets are a follow-up after
inspection of the fixed-third controls. No coefficient is fitted here.
These are simulated expectations, with no claim of finite-shot precision.

## Does the contact start exchanging on its own?

The charge **stays at the same address** before the terminal comparison.
Both stocks have load one. Ordinary service at either end returns the
same word even with a different neighbour. All 224 ordered checks on
the two orientations and two coins agree. A booked full swap instead
moves the charge and changes the link by three thirds on all eight
branches. Under free field evolution every such address probability
is conserved for any incident electric history. This rules out
activation of the [previous moving-charge reader](../birth_line/README.md)
on this released pair. There is no density-response half point with
which to select a timing for the [ten-link comparison](../../experiments/screening_timing/README.md).

What changes freely is the phase. The electrical signal changes how
the two alternatives add in the final charge comparison. On separate
copies, compare opposite quarter turns and sum the resulting contrast
over the same clocks. The first-record phase at 1 and 26 independent
optical profiles predict when the contrast falls to half its value at
s = 1/64. Here both other pairs are on their unchanged branch.

| Receiver | Charged line per record | Predicted half interval | Measured half | Fraction at .067 | Half with others unread |
|---|---:|---:|---:|---:|---:|
| 1 | .069520 | .07296–.07324 | .073099 | .54564 | .078782 |
| 10 | .061537 | .06531–.06584 | .065578 | .48868 | .065681 |
| 25 | .060290 | .06414–.06464 | .064391 | .47903 | .063104 |

The isolated forecast correctly puts 1 above half at .067 and the
others below. At 25, changing only the other two words moves the
half point between .058120 and .068833. Even the isolated half shifts
to .074969 if the slow reference is doubled to 1/32. These distinctions
matter when identifying the physical scale.

## Which interaction has been established?

Divide the conditional phase shift by the independently propagated
signed seam signal accumulated at the receiver. This cancels the
receiver's internal phase and visibility. At all 12,264 resolved
comparisons the answer is 1/18 to within 6 × 10⁻¹¹. Planting a 5%
excess in this phase on control readings gives .0583333. The monitored
comparison can distinguish the two coefficients. Its unmodified result
depends on one fixed electrical coupling, charge coherence and free
propagation. A loss of coherence alone can hide the whole signal.

The [OW-23 criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
permits an [alternative origin](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
of the measured variation. This establishes a scale-dependent effective
response on released pairs. It leaves open a varying interaction strength
after independent calibration, and selection of a physical onset. The
smallest isolated charged transfer on this sphere is a comparison between
two placements of the same total charge. It establishes no mass ordering
over all charged sectors. There is no claim of a unique physical scale
outside these clocks and this preparation.

## Replay

Use release `20261203-electric-seams-v1`, complete Level 1 sphere, seed
2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The archive fixes the primary services and geometry. The radiation vacuum,
action scale, chart, clock extension, reference with zero initial change,
coherent terminal meter and fresh copies are supplied. The new histories
are predictions on that construction.

Run from RER with Python, NumPy, SciPy and SymPy. The calibration and
readout use committed data. The two chart replays also require Node,
the adjacent Collider checkout and the mounted release. Pass
`--archive-only` to those two commands to check the bundled archive
without the mounted manifest.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.released_onset
d=model/candidate_laws/reciprocal_seam/openwave/row_23/released_onset
python3 -B -m "$m.prediction"
python3 -B -m "$m.acquire"
python3 -B -m "$m.compare" | diff - "$d/comparison.json"
python3 -B -m "$m.check"
python3 -B -m unittest "$m.test_release"
(cd Lean && lake env lean -DwarningAsError=true -j1 "../$d/Release.lean")
~~~
