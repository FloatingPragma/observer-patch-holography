# What can the charge clock read on the finite survey?

**The lowest selected price is about .02321 radians per
matched count. It fails the free response test on all
three axes.** The [periodic price](../bulk/README.md)
of .00926 requires a continuation of the survey.
Neither reading identifies an electron rest energy.

[Design](PLAN.md) · [Local field exclusion](FIELD.md) ·
[Two reflections and work](CLOCK.md) · [Tag comparison](tag.py) ·
[Replay](experiment.py) · [Checks](test_survey_clock.py) ·
[Scalar identities](SurveyClock.lean)

## Which construction?

Use only the 56458 available moves on the 11778
[registered bookings](../README.md) at Level 202 radius 3000,
run `20261203-electric-seams-v1`, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 uses the optical steps.
Home 1597151106 uses signed routes. They align their axes
and use the separation of reports 0 and 1631 as one length.
Each counts continuing records after its own release.
The calibration matches counts and fixes the work unit.
Both use the same registration. The replay includes the
two input digests.

Charge is assigned to the lower 5 at the first mark.
The second carries a neutral 4. Use the paired electric
paths with a fixed return, the trivalent memories and
the two-component tag. Give the detector a held arm and
a kinetic arm. Use the two-reflection clock and price
its positive angle. Supply coherent field adjustment,
spectral preparation and phase access. These comparisons
use calculated instruments on the registration. The
[native v4 control](FIELD.md) disagrees even on moving
a marker between reports 0 and 6. The electric field
sensitive to both reports is an extra construction.

## What do the two homes read?

| Choice | Mean held contribution on the line | Extra work | Total |
| --- | ---: | ---: | ---: |
| One return vote per booking | .02006031 | .00315331 | .02321361 |
| One per incident path | .02002756 | .00316645 | .02319402 |
| One path per move, equal booking votes | .02777306 | .00430021 | .03207327 |

Use the first row for the full comparison. Work intervals
from the field and motion effects are [.0231888,.0232374]
at observer 0 and [.0231895,.0232381] at the second home.
The one-count acceptance at observer 0 predicts return
probabilities [.53688,.54800] and [.00544,.00922] on
the 16th and 32nd two-count comparisons. The corresponding
frequencies are .54251 and .00723. Both homes also pass
the [mixed direction test](CLOCK.md). Credit below .046387
at the tested lower endpoints refuses the two opposite
copies. The upper endpoints above .046481 admit both
forward and reverse, including .00000707534 for bridges.

On any fixed nonnegative return each of the 933 complete
stars has a neighbour with higher field price. The
[integer voltage trials](FIELD.md) use at most two steps.
For the first setting the [mask bound](CLOCK.md) on the
response relative to the free prediction is below .920,
.796 and .800 along X,Y,Z at both homes. With one path
per move the bounds on Y and Z are below .88. A change
of return or routing can change the total. The tests
exclude using this line as the free periodic reading
at the declared calibration. They give no estimate in
laboratory units.

## Does the marker have to move in the exchange test?

On the selected doublet P compare opposite scalar
[area commands](../current/ANGLES.md) of amplitude 1/256.
With acceptance effects S₊ and S₋ the difference arm of
the two reflected inputs gives P(S₋−S₊)P. Reversal
makes each matrix traceless and Hermitian. For the three
orientations their real Pauli vectors span three dimensions
with smallest singular value above 4.3 × 10⁻⁶. The two
planar orders have normalized difference probability
.98527. The corresponding unamplified acceptance for
the difference of the two orders is only 4.63 × 10⁻²².
This is a calibrated angular response. A general law of
spatial rotations is not implied.

To identify the carrier within two alternatives, supply
131071 coherent amplification rounds with reflection
about the selected input and output subspaces. This
setting uses the pilot amplitudes. Both singular values
of each odd matrix are the same s. The selected amplitude
becomes sin(262143 asin s) by rotation in each success
plane. Use the Y command and a scalar reference of that
amplitude in opposite phases. On independent mixed inputs
select like or unlike eigenvectors. Each filter succeeds
with probability .89897/2. Position selection then keeps
the two tags at an ordered start of a registered circuit.

Keep neutral markers at all circuit positions, adding
spares at the vacant destinations. Gate just the lowers
along the first rail and assign each occupied position
its paired field. The controlled gates compensate the
holding phases and adjust the fields reversibly. In
the [three- and four-position experiments](../assignment/EXCHANGE.md)
use the first available continuation per ordered start.
For the triangle the score is P(02)−P(12). For the
square it is twice P(02)+P(13)−P(03)−P(12), with the
factor applied to the entire difference. Include missed
starts and failed filters as zero.

On the flat memory sector the score conditional on a start
is the squared overlap of the two selected tags at the
actual sites. The calculation sums the local column
overlaps at 58686 triangle and 51636 square starts. It
also evolves the tagged occupations at the most probable
start and checks the physical port words there. On the
square the mean scores are .99965 for like selections and
.00035 for opposite ones. Parking the selected tags on
the neutral markers instead leaves a common output of
the tags on both histories. With the same prior filters
and activation this predicts +1 for either selection.
Bypassing the memories with indistinguishable lowers
predicts −1. A phase applied only to an occupied edge
can affect the triangle. The square avoids this ambiguity.

For observer 0 the unconditional square intervals are
[.0001563,.0002211] and [−.0000322,.0000326].
Parking predicts .00018869 in both trials. The raw
two-filter acceptance including start selection without
amplification is about 1.20 × 10⁻²⁵. This distinction
requires the supplied coherent apparatus and compensated
gates. It does not exclude other engineered couplings.

## Precision and replay

Use 2³⁶ synthetic copies per setting with seed 2026120202,
the home address and single-path multiplicity. Per rate
use two-sided risk .00025. The [clock and exchange](read.py)
use Hoeffding intervals. For the [position masks](recoil.py)
invert |observed−p| ≤ √(2pt/N)+2t/(3N), t = log(2/risk),
by the Bernoulli Bernstein bound. Count six clock rates,
eight signed-score frequencies and nine mask rates per
bank. The two home banks and one changed bank give union
risk at most .01725. This covers simulated sampling.
The calibration, coherent amplification and numerical
factor checks carry separate assumptions.

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion
python -B -m "$m.survey_clock.experiment" --audit
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.survey_clock"
```

Omit `--audit` for the comparison without the sparse
negative index check.
