# Independent audit of the released radiative packet

**OW-04 is Demonstrated locally for a prepared radiative quantum. Expected
OpenWave mark ⚠️. Hold filing.** On the complete Level 1 sphere the
detectors identify one excitation in the propagated packet long after
the launch ends. Free propagation preserves that occupation. Omitting
part of the first free step destroys the result on the same preparation.
The conclusion concerns the heralded packet. Persistence of a material
stock, binding, a fixed spatial shape and a photon identification with
two physical polarizations remain separate questions.

I reviewed the [design](DESIGN.md), [follow-up](CONTROL.md), [launch](launch.py),
[two-arm receiver](receivers.py), [counter](measure.py), [finite algebra](Flight.lean)
and [records](readings.json), SHA-256
`96455cc52871de12178d466783a4d9542bc4d0a9dc0df5a4821fdbea15f86289`.
The review used release `20261203-electric-seams-v1`, seed 2026120113,
Level 1 sphere, catalogue SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
The Level 202 aperture, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`,
is a separate three-face comparison. Its matched origin does not establish
the same preparation on a complete large sphere.

## What the two measurements establish

A balanced splitter with vacuum at the second input sends n incident
quanta into both outputs with probability 1−2¹⁻ⁿ for n ≥ 1. The same
formula holds on every multimode word of total number n because each
mode has the same splitter and the test sums over output modes. Both
clicks therefore have probability at least 1/2 on the whole sector n ≥ 2.
If D is the probability of neither click and B of both, total single
occupation is at least 1−D−2B. This bound needs calibrated collection
of all modes, no background, and the stated splitter. It requires no
source model.

The second reader estimates exactly one in a specified receive mode,
allowing other modes to be populated. Angular averaging removes
off-diagonal number terms. On input m the integral is

    ∫₀^∞ exp(−y) (1−y) Lₘ(y) dy = 1 if m=1, otherwise 0.

This follows by Laguerre orthogonality. The absolute weight before
multiplication by the averaged characteristic function integrates to
8 exp(−1/2)−2. The receiver uses the corresponding signed binary
estimator. I also projected two unequal complex two-mode examples in
the number basis, rotating to the selected mode (1,−i)/√2. The arm
pairs were ((.25+.3i,−.1i),(.1−.2i,.33)) and ((.1i,.2),(.25,.1i)).
The marginal
probabilities .14087879945 and .44765220076 agree with the characteristic
function calculation within 2 × 10⁻¹⁵.

The two number projectors commute. On identical copies, a lower bound
on the joint probability follows by adding the marginal lower limits
and subtracting one. Independence between the two detector conclusions
is unnecessary. The modes are specified by the real seam and face-flux
prediction, independently of the output clicks. The prediction agrees
with direct oscillator propagation. It uses the same assumed field law.

I recomputed the one-sided binomial limits at .01/(67·6·7·2) from the
saved counts. The minimum joint lower limit at the six measured delays
on the 66 sphere preparations is **above .98632** at simultaneous 99%
coverage under this sampling model. At count 150 the initial and
reverse templates give upper limits below .328 and .338, respectively.
Thus an arbitrary single quantum and a quantum left at the launch
mode are both weaker claims than the one tested here. The simulated
counts integrate over ideal meter settings before sampling. Statistical
coverage excludes calibration and implementation errors.

## Raw launch, missing return and independent check

I flagged the common displacement of the two timed circuits in the
initial centred calculation. Its squared norm ranges from .0016945
to .0056436 on the sphere. The revised sphere comparison retains it.
For coherent amplitudes a and b, put r=exp(−‖a−b‖²/2) and
u=exp(−i Im⟨a,b⟩). The source uses the phase from its own interference
calibration. The odd flag probability is (1−r)/2, about 2.45% to 4.35%.
The single component on those launches is

    (exp(−‖a‖²/2) a − u exp(−‖b‖²/2) b) / √(2−2r).

The observed conditioning is entirely at the sender. Across the 66
count-zero splitter banks, 610,488,452 of 17,716,740,096 simulated
launches were heralded. The persistence bound cannot be applied as an
unconditional preparation probability.

For every sphere launch I independently constructed the number columns
of both amplitudes at dimensions 44 and 68 per oscillator. I convolved the
two squared columns and their complex cross term for the total-number
distribution. Its one-quantum probabilities .99422904 to .99796099
and its splitter distribution matched the analytic values to within
3 × 10⁻¹⁴. I then formed X=(â+â†)/√2 in the same truncated number
basis and applied the matrix exponential exp(−igX²) for each mode,
g=hk/(2ν). For each arm I multiplied the projected vacuum amplitudes
of every mode except one, taking the one-quantum amplitude there.
I combined the two arms with the same calibrated u before squaring and
summing over that mode. Both truncations gave **.08071308 to .08326460**
for the missing first return, within 3 × 10⁻¹⁵ of the unrounded
`Paths.kick` and 5 × 10⁻¹¹ of the receipt. This numerical check tests
the unequal-arm phases as well as the overall normalization.

The [registered step](../../../SPEC.md#electric-seams) rotates each
vacuum-normalized oscillator. The second-quantized map carries every
number sector into itself and carries the selected packet projector to
the propagated one. That finite implication extends the measured launch
to all free steps on this chart. It does not require a preferred positive
action scale once the preparation and detector are expressed in the
same units. Changing the action scale can change the launch probability.
The rotation and splitter inequalities have separate Lean checks.
The quantum representation, its vacuum and the ideal measurement
operations remain explicit hypotheses.

## Standing

The [row test and review history](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4)
allow a prepared particle and ask about free persistence. The charged
apparatus is withdrawn, the whole registered sphere participates and
the changed update fails. The original loop and its timing were known.
All eligible six-edge launches were retained. The conservation argument
does not select a launch by its persistence. The coherent source, c4/c5
realization, clock convention and ideal detectors justify a conservative
partial-credit forecast under the [maintainer's ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690).
The tests are exploratory. The changed-step and raw-arm comparisons
were added after inspection. A submission still needs its own prospective
design, independent package review and pin decision.

I replayed `measure` against the receipt, ran all four flight tests and
checked `Flight.lean` with warnings treated as errors.
The number-basis and interval calculations above were separate audit
calculations. They reuse the launch amplitudes and chart. They do not
constitute an independent simulation of the source or a laboratory result.
