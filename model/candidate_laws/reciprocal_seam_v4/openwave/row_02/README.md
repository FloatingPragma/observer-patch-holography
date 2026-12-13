# Row 02 · What could an observer use as a rest energy?

**Registered v4 · Open locally · Expected 🚧.** [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L94-L137) · [Assessment](../REVIEW.md) · [Specification](../../SPEC.md)

**[Measure the shift after a collision](../rest_reference/passage.md)** and compare the outgoing signal with the target and probe sent alone. The corrected phase estimate is 1.85428 radians per sweep versus 1.85459 on a separate stationary reference. The [actual finite packet](../rest_reference/packet_clock.md) reads 1.85311 [before and after](../rest_reference/outgoing.md) at the quoted precision. Its placement remains [compact after passage](../rest_reference/continued.md) in the tested window. These relative measurements preserve the number of stocks. A common price for creating each stock still cancels.

[Three stationary charge frequencies](../rest_reference/refraction.md) recover an inertial coefficient of 2 per two-link cell and five-count sweep. A second launch checks a predicted ratio on the far side. The [moving pulse](../rest_reference/step.md) detects a relative price but also a whole-turn ambiguity. The same inventory is present at each stop, so an arbitrary common stock cost still cancels.

[One local charged impulse](../rest_reference/local_force.md) predicts an inertia of 2 and a relative gap of π on the seven holders. The [measured currents](../rest_reference/shell.md) exclude reading that gap as twice the rest energy of opposite relativistic branches using translation phase and sweep phase. The nonlinear sine relation holds on the alternating continuation. The launched pulse can disperse.

[Swap which pattern receives the impulse](../rest_reference/gap_mass.md). A stationary two-upper gap of 1.287002 radians per sweep appears to give an inertia of four. Moving the reference accounts for this result. [Interfere a compact pair with two distant uppers](../rest_reference/pair_inertia.md). The signed inverse curvatures agree but the phases differ by 1.854590 radians per sweep. Both controls count the same stocks on both arms. They leave the absolute rest energy uncalibrated.

A [round trip one count later](../influence/README.md) gives a relative field price. Every complete arm carries the same stocks for the same duration. The change in field price survives while any common price per stock cancels.

A [short calibration](../threshold_readout/origin.md) predicts the stationary frequency from four early probabilities. At count twenty [B’s neutral occupancy](../rest_reference/discrimination.md) separates all twelve coherent histories despite shared frequencies. Knowing the history still leaves the price per conserved upper arbitrary.

## Can one charged preparation supply both readings?

[Two compact signals](charged_pair/README.md) each carry one lower and
one upper. The same 200 holders measure their stationary frequencies
against separated reports and their responses to opposite kicks. At
one milliradian the moving records predict both relative rest readings.
The direct square-root fit to two larger kicks misses the measured
split. Fewer than 10% of unfiltered openings give a close pair at count 100.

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
sweep eigenphases modulo 2π up to one common shift for each background.
They do not select an unwrapping or a common energy zero. Relative phases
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
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_02 model/candidate_laws/reciprocal_seam_v4/openwave/rest_reference/{beat,discrimination}_test.py
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_02/ChargeReading.lean)
```
