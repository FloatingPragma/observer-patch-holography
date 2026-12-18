# Can one electric reading account for every first change of D's entropy?

**2a · Observer measurements and 2b · Shared comparisons.** Start with
the [finite four-outcome register](CUT.md). The exterior consists of
C and A, the interior of B and D. The first comparisons of C and D
locate the discrepancy on one of four seats. The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
uses three independent comparisons to cover all redistributions of
these seats. We apply this test to an information measurement. An
independent proper-area survey is still missing.

[Lean proof](Row.lean) · [Reader](row.py) · [All four panels and covariances](row.json)
· [Controls](test_loom_row.py)

## What the comparison must predict

At the fair reference, the entropy derivative in bits of D's three
reports is \(b+d\), where lower-case letters denote changes in the seat
probabilities with \(c+a+b+d=0\). Suppose a separate detector has the
four conditional means \(M_C,M_A,M_B,M_D\) in bits. For its mean change
to cancel D's entropy change for **every** redistribution at this point,
it is necessary and sufficient that
\[
 M_C-M_A=0,\qquad M_B-M_D=0,\qquad
 (M_C+M_A-M_B-M_D)/2=1.
\]
The [Lean result](Row.lean) tests a basis of the zero-sum variations
and proves the converse. Multiplying by \(\log2\) gives nats. These
comparisons cover redistributions with fixed conditional means.
An instrument whose calibration itself changes needs a separate term.

For the existing AB electric detector \(M=I_0+\delta J\), the
[conditional identity](Cut.lean) gives means \((1,1,0,0)\). This
derivation uses the field equation and the specified instrument.
C and D determine the seat separately. Their classifications serve
only to group the meter readings. Homes 0 and 319 can reproduce the
same L2 comparison after the final delivery.

**Control.** Twice the event that C received gives \((2,0,0,0)\).
It predicts the right mean at the fair preparation and the right
derivative under a change of the central split alone. For a
redistribution from A to C at fixed exterior weight it changes by
two bits per unit and D sees no change. The Lean proof shows precisely
when it works, \(a=c\). A further fresh fair comparison conditional
on being outside would have mean \((1,1,0,0)\) after doubling.
The extra comparison and the original move are different instruments.

## Direct test on the same eight settlements

Keep each seat's electric mean separate. For each write collect
signed edge coefficients in a four-row matrix W, one row per seat.
Propagate the common loop errors through the full covariance
\((2 WW^T+(13/25)(WB)(WB)^T)/s\) from [electric balance](BALANCE.md),
sum over writes and divide by seat counts before taking contrasts.
These errors are conditional on all transfers and opening differences.
The measurements reuse the same trials as the one-direction comparison.

| Sample | C minus A | B minus D | Exterior minus interior |
|---|---:|---:|---:|
| Predicted, bits | 0 | 0 | 1 |
| 80 homes, 31 encounters | 1.846 ± 1.310 | −0.544 ± 1.275 | 1.598 ± 0.914 |
| 320 homes, 418 encounters | −0.149 ± 0.349 | 0.330 ± 0.349 | 0.929 ± 0.247 |
| 320 without longest, 248 encounters | −0.116 ± 0.448 | 0.174 ± 0.460 | 0.281 ± 0.321 |

On all L2 runs the three-component χ² is 1.17 against the conditional
identity, 17.61 against the observed opening indicator alone, 15.13
against constant response and 38.92 against twice C's original move.
All use three degrees of freedom at the stated calibration. Without
L2-6093 the corresponding values are 5.21, 1.15, 1.00 and 28.24.
The shorter panel cannot resolve the exterior contrast against zero.
On L1 the original-move control even has the smaller discrepancy.
The separate subtraction test removes exactly the transfer from
the recorded closing channel and recovers the predicted change in
all four seat means.

## Which part of the gravity paper remains?

The meter measures the information left open by D's particular report.
Assigning its value to a proper rim would encode the desired equality.
The [stationarity theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
needs a matched fixed-volume family. The paper's ruler (prop:ruler)
uses two more homes and independently selectable directional questions.
The C and A seat split alone gives just one binary probability conditional
on being outside. Its Fisher matrix for any three preparation coordinates
is an outer product of one gradient, with rank at most one. It cannot
supply the three-dimensional ruler on its own. This limitation concerns
that specific seat reader.

The next discriminating measurement would use a separate directional
ruler to match volumes and measure the same three contrasts on a rim.
A survey at fixed radius is an explicit control in prop:fisher-contraction.
Only after the geometry and regional stress readings are linked to
the same events can the [ten-frame bound](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
be applied. No gravitational acceleration is inferred here.
