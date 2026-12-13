# Row 02 · What could an observer use as a rest energy?

**Registered v4 · Open locally · Expected 🚧.** [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L94-L137) · [Assessment](../REVIEW.md) · [Specification](../../SPEC.md)

A [round trip one count later](../influence/README.md) gives a relative field price. Every complete arm carries the same stocks for the same duration. The change in field price survives while any common price per stock cancels.

A [short calibration](../threshold_readout/origin.md) predicts the stationary frequency from four early probabilities. At count twenty [B’s neutral occupancy](../rest_reference/discrimination.md) separates all twelve coherent histories despite shared frequencies. Knowing the history still leaves the price per conserved upper arbitrary.

## Which observation would count?

Observers must recover a localized excitation selected by the dynamics. They must recognize the same excitation in a rest comparison and a second, independently calibrated measurement. One anchor may set its rest energy to 511 keV. The resulting prediction of the second measured quantity is the test. We have used no keV input.

## Two measurements and their limitations

1. **Charge and occupancy at B.** At the [first Level 202 preparation](https://ldc.floatingpragma.ai/?law=reciprocal_seam_v4&home=1442341204) compare terminal copies at even local counts. B can distinguish an upper from a vacancy by combining its negative and occupied frequencies. The [stationary comparison](../rest_reference/README.md) predicts a line at 0.86217157 radians per sweep. A changed electric setting separates two coincident transitions. An added phase common to every placement of the upper cancels exactly. This is a relative line inside the prepared triple.
2. **Travel and gain.** A [neutral guide](../transfer/shell.md) gives the same inferred inertia from three combinations of launch, displacement and delay readings. Substituting its square-root energy as the displacement generator incorrectly predicts that a [separate phase difference](../transfer/action.md) vanishes. Mario’s [draft study](https://github.com/FloatingPragma/observer-patch-holography/pull/1334) motivated eliminating the spatial phase. The v4 formula uses the registered alternating exchange. No inertia or species assignment transfers from the other study.

## Charge and recoil on the same release

At A = 1442341204 the [stationary comparison and electric impulse](RECOIL.md)
use the same charged triple. The [sharp-launch reader](SHARP.md)
recovers the two first responses from ordinary starts and terminal
order signs across all twelve settings. A free recoil interpretation
fails a second delay even allowing an arbitrary fixed position ruler.
For each lowest mode the two within-sector gaps and the first two
displacements predict the later response.

A separate [charge-pair experiment](PAIR.md) on Level 1 subtracts
the connection cost using different path lengths. Shifting the
compensating colours changes the resulting end price. One oscillation
survives that change by a two-dimensional symmetry. It measures
conversion between a charged pair and two neutral ends.

## A kinetic mass from a sharp negative release

On the [long Level 202 guide](GUIDE.md) the probability of return to
1375516541 fixes a kinetic inertia of 2.0012068 to 2.0012090 sweeps per
squared cell. Two early stops predict the later return peaks. A second
measurement uses six delayed returns with calibrated impulses and no
early counts. Changing the boundary field shifts both readings.

## A gap and inertia on the same untreated charge

On a [25-holder Level 1 path](STAGGERED.md) two early returns at
40 predict ten later returns and a separate travel measurement. An
end detector extends the test beyond the first reflection. Changing
only the electric preparation shifts the half-gap and inertia by
different factors. A common conversion between them fails.

## Which frequency is still missing?

[Two stops and coherent launches](TOMOGRAPHY.md) recover all 25
frequencies on each finite path up to a common shift. Relative phases
from the second stop remove the separate row ambiguities of the first.
Any label preserved by a sweep and the sharp left endpoint detector
acts by one scalar on this sector.

## Where the inference stops

The charged responses describe the specified apparatus. The neutral
guide and the Level 1 charge pairs have separate preparations.
A common price on every lower contributes an equal phase to the
compared alternatives. The [constant-offset argument](../consensus/REFERENCE.md)
therefore applies. The readings give neither a free rest energy nor a
unique electron assignment.

## Replay the comparisons

From the repository root with the model test requirements installed, run

```sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
for study in pair oscillation recoil sharp guide staggered tomography
do
    python -B -W error -m "$p.$study" || exit 1
done
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_02
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_02/ChargeReading.lean)
```
