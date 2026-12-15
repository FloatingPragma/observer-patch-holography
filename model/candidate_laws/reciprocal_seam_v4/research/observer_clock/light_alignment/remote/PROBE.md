# What does one remote observer need to read?

Use the [contacts and preparation](README.md) with the
[separate source](../pair_source/README.md). During
calibration only, the aperture can prepare another lower
and dual across its own link. During the charge experiment
it has an ideal coherent comparison of the two opposite
electric work phases. The apparatus does not receive a
copy of either occupied position.

[Debit calculation](payment.py) · [Reader](detector.py) ·
[Oscillator check](test_remote.py) · [Identities](Remote.lean)

## Calibrate against paid preparations

Hold the original pair at one of its four possible
placements. Let F be its minimum field, P the orthogonal
projection onto potential differences, u the oriented
unit write at the aperture, χ = 1/108 and j = 3. Use
the [same positive register](../joint_price/SUPPLY.md)
on fresh copies to buy the two held preparations with
additional writes ±ju. Reverse the order of lower and
dual for the opposite sign. The minimum field increments
are

    δ± = χ j² ‖Pu‖² ± 2χ j u·F.

Equal free fluctuations cancel. Opposite scalar additions
to the lower and dual also cancel. Measure y = u·F as
(δ₊−δ₋)/(4χj). This defines the response in calibrated
electric units. It requires the assumed field action
and matched probe costs across signs.

The [integer minimum test](../pair_source/FIELD.md)
encloses all 28 sharp prices. Scan the incoming credit in
steps χ and use bins of width χ/2²⁶. The next oscillator
lies at least 1/20 higher. At the first responding step
no higher line is accessible. One negative increment,
about −.00128234 at 1194–1205, pays back into the
register at step zero. The [replay](payment.py) includes
both edges of every possible credit bin. The maximum
resulting radius on y is below 3.73 × 10⁻⁹.

The squared vacuum overlap after a sharp write is
exp(−Σ α²), with the [displacements](../joint_price/SPECTRUM.md)
computed on the transverse axes. The sum is bounded by
χj²/sin(1/20), so every responding calibration has
probability above .1887 for one link. Also measure each
original held price from blank. On a sharp path of length
ℓ ≤ 5 with distinct links the squared write norm is ℓj².
The same success bound therefore takes the power ℓ.
Use 128 independent attempts per step on each added probe
and 2¹⁷ for each original load. A union bound over the
28 first responding steps gives a miss probability below
6 × 10⁻¹¹. Keep all refusals. Discard a survey
with an unresolved calibration. This switch uses the
whole generator. Its availability is a separate premise
from the local experiment that uses the table.

## Turn the work into a binary record

Stop the charge exchange at the specified local count.
Keep all field visits. The energy change when disabling
a contact is the negative of its mean g(I−X) on that
copy, using the transported exchange X. No register
measures X on the continuing copy. A switch that
retained information about X could change the response.
On a fixed position sector write the local electric
operator at visit n as

    Eₙ = y + Σₘ [cₘ exp(−inθₘ) bₘ + adjoint].

Here b annihilates the held vacuum for that sector.
For a real orthonormal transverse basis with link
components uₘ, |cₘ|² = uₘ² tan(θₘ/2)/(2χ). This is
the [contact quadrature](../depth/CONTACT.md).
The position need not be sharp before stopping.
The subsequent operations are diagonal in position.
Interference of different position words therefore
drops out of the record probabilities. The joint field
can be entangled with the words, label and reference.

A balanced local bit controls two opposite signed
comparisons. At visit n translate the electric argument
by ±j, compare the square with the untranslated square
and undo the translation. Specifically, supply a
calibrated pulse of strength τₙ with action

    exp[−iχ τₙ ((Eₙ ± j)² − Eₙ²)].

This extends the [closed excursion](../depth/CONTACT.md)
by variable pulse strength and a sign reference.
It supplies a temporary charged probe, coherent
reversal and an apparatus able to expose this factor
separately. There is no retained debit distinguishing the
two arms during this comparison. The scalar term χτₙj²
is common. The work bound below concerns the field
during the comparison. It excludes the cost of providing
and resetting the controller.

Choose the two extreme remaining calibrated values a,b.
Let κ = π/(2(b−a)), τₙ = κwₙ/(2χj), with w the sum
distribution of twelve uniform integers from 0 to 4095.
All strengths are below one. The two arms have phases
±κy up to a common scalar and a residual displacement.
A reference at a gives positive probability
cos²(κ(y−a)) in the ideal scalar case. A positive
answer rules out b. A negative answer rules out a.
Keep intermediate cases for either answer. Repeat
until one placement remains. Each comparison uses
49,141 successive visits, including the first at index
zero. Budget three blocks, counting every visit on
the receiver's matched clock.

## Bound the disturbance and errors

A product of these linear oscillator displacements has
a scalar commutator phase quadratic in the signed drive.
It agrees on the two arms. The absolute residual
amplitude on each oscillator is

    κ |cₘ| |Σ wₙ exp(inθₘ)| ≤ κ |cₘ| (40/4096)¹².

The bound uses the [field gap](../pair_source/PULSE.md).
For r transverse copies, Σ |cₘ|² ≤ r/(2χ). The split
control uses r = 2 and reads the sum of the two
transverse fluctuations over the same longitudinal
field. It retains the common-field voltage calibration
because every held field price is unchanged. Let h
be the resulting norm bound on the displacement.

For a vector with mean oscillator number at most N,
the norm change under this displacement is at most
h(√N+√(N+1)). Integrate the derivative along the
displacement and bound annihilation and creation
separately. A field price below .25 gives N ≤ 5.
This holds for the priced lines and the weak drives
by positivity of static, oscillator and exchange terms.
For each block compare with the ideal scalar circuit
before that block, including its answer history. In
that circuit the position filters commute with field
energy and leave the sum of branch energies unchanged.
Use the largest κ on the coherent direct sum of those
histories. This gives the same bound on the whole
vector without conditioning on a rare answer. Adding
the three block errors bounds the event probability
change. The argument includes conditional choices of
which two candidates to compare.

At an extreme, the wrong scalar answer has probability
at most (κe+10⁻⁸)², for voltage radius e and a supplied
total angle error of at most 10⁻⁸ per comparison. The
window shape and timing are assumed exact. Sum this
and the displacement bound over three blocks. The
resulting total misclassification allowance is below
7 × 10⁻¹³ at all three apertures. This is a specification
for ideal hardware. Uncalibrated phase drift over the
long windows would invalidate it.

On each balanced drive the two linear cross terms of
the mean oscillator price cancel. The residual mean
price summed over the three blocks is at most 6h² since
θ < 2. At an intermediate visit the partial geometric
sum is bounded by max(w)/sin(θ/2). Indeed the weights
are unimodal by successive convolution with uniform
windows. Summation by parts bounds the prefix by its
total variation with zero ends divided by 2 sin(θ/2).
With max(w) ≤ 1/4096, the added peak mean price within
a single block is at most 2r(κ/4096)²/χ by θ/sin θ < 2.
At 1194–1205 this bound reaches .204 for the common
field. A small final disturbance does not imply a
cheap intermediate drive. Measuring the label and
restoring the charge exchange require their own work
accounts.
