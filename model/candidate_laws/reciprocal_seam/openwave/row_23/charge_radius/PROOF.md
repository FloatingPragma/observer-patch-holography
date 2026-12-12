# From the two endpoint counts to the half point

[Design](DESIGN.md) · [Results and scope](README.md) · [Radius algebra](Radius.lean) · [Numerical bounds](bound.py)

## One contact and two spatial readings

The [birth calculation](../birth_line/PROOF.md) and [price check](../birth_line/contacts.py)
apply to these holders and the same parked exterior. In a given private
coin the coherent strict birth is the odd combination of upper left
(Z = +1) and lower left (Z = −1). Both coins give this same sign.
Write X for the registered interchange. The charged lower at either
address is the only moving charge. In neutral exchange actions the
two-address generator after dropping common terms is

    H = (−X + δZ)/2,      δ = a(F−3/2)/3,      Ω² = 1+δ².

F is the oriented prebirth flux in thirds. The two words read F and
F−3. The prior range −33/68 ≤ F ≤ 26/17 and 0 < a ≤ 1 imply 1 ≤ Ω ≤ 1.2.
All formulas below use the same generator during waits and between
pulses. Only that broad inequality enters the error estimates.
The predictor receives neither F nor the beat.

A charge readout is a two-point distribution with support separated by
one enrolled bond of length d. A line of H has mean signed address
±δ/Ω. The two lines have different centres when δ differs from zero.
Each has the same rms **charge radius about its own centre**

    R² = d² p(left) p(right) = d²/(4Ω²).

This is also the squared magnitude of the off-diagonal matrix element
of the position d(1−Z)/2 in the line basis, since there is only one
other line. The following two comparisons recover it without selecting
an energy or reading out an oscillation period.

**First comparison.** Wait for the sum T of eight independent uniform
integers from 0 to 15, in neutral actions. The fixed weights give

    |E exp(iΩT)| = |sin(8Ω)/(16 sin(Ω/2))|⁸ ≤ (3/23)⁸ < 10⁻⁷.

Here sin(1/2) ≥ 1/2 − (1/2)³/6. The polarization (expectations of X,Y,Z)
of the initial odd word is (−1,0,0). Its projection along the rotation
axis is (−1,0,δ)/Ω². The perpendicular component of the weighted mean
has norm at most the displayed bound. Put x = 4R²/d². In the projected
mean the fraction of lower-left outcomes and the odd comparison satisfy

    z = 1 − 2p(left) = δx,     z² = x(1−x),     p(odd) = (1+x)/2.

On separate copies compare the two words coherently by the odd
exchange projector. Only the bit p(odd) > 3/4 with margin is used.
Then x > 1/2, and the unique root is (1+√(1−4z²))/2. Use ±10⁻⁷
on z, including the probability counter. The bit matters outside
the prior interval. For instance δ = 1/4 and δ = 4 have the same z
and different line widths. Incoherent address marks instead give
p(odd) = 1/2. A high odd bit by itself does not establish a strict
birth. Its launch sign is checked separately.

The pooled rms size about the pooled centre has 4R_pool²/d² = 1−z².
The squared-radius difference in these units is (1−x)², the spread of
the line centres. Equating this pooled size with the within-line
radius makes a different prediction on the original return.

**Second comparison.** Read the location before the same random delay
and again after it. Retain either first result. The exact chance of
switching given either first address is (1−cos ΩT)/(2Ω²). Thus half
the mean squared displacement estimates R² to within 10⁻⁷ d². This
check starts from a marked address on separate copies. Marking before
the work assay would erase its signal. No displacement measurement
is used to narrow the first comparison.

## The local current ruler

The commutator i[H,d(1−Z)/2] has norm v = d/2 per action. Measure that
speed independently. On each sharp starting address use one or three
exchange-only quarter turns to launch opposite quadratures. Restore
the electric term and read the other address after τ = 1/128 action.
The two launch probabilities for a switch differ by sin(Ωτ)/Ω.
Dividing by 2τ gives (v/d) sinc(Ωτ), with sinc between
1−(1.2τ)²/6 and 1. The reader allows another 10⁻⁹ in speed for the
endpoint counts and neutral clock rounding. This measures a current
on the charged contact. It requires no signal speed in surrounding
space.

Consequently Ω = v/R. The [Lean lemmas](Radius.lean) prove the
algebra, branch uniqueness, pooled variance excess and threshold
comparison in d units. They take the two-word reduction, widths and
speed above as hypotheses. The [earlier Lean file](../birth_line/Birth.lean)
checks the undriven rotation polynomial and impulse algebra.

## Which work changes?

Writer A lowers the flux by one during a dwell and restores it.
At terminal readout independently make that same unit write with
probability ε. B pays W = (1−2E)/18 for the last exchange, where
E is the target flux in thirds. The exact price difference due to
the terminal lottery is ε/9 on **each** word. Setup costs are outside
this meter. The blank has the same random wait and final window,
with A absent. Form C = 9(mean W − mean blank)/ε, then G = C−1.
All durations are measured on the neutral reference.

For the projected mean the [short-write calculation](../birth_line/PROOF.md#work-of-one-charge-responding-to-the-other)
gives the change in z per unit dwell at remaining time u as
−a sin(Ωu)/(3Ω³). Thus an envelope f gives the weak excess

    G[f] = a/(2Ω³) ∫ f(u) sin(Ωu) du.

A rising exponential exp(−su) retains 1/(1+(sR/v)²) of the static
excess a/(2Ω⁴). This is the half point of the **induced part** of the
A-to-B work. In terms of the independently calibrated length v/s it
occurs at R. The bare direct term stays one. The static reference
is measured on separate copies using f₀(u) = Pr(T > u). Integrating
this envelope against the sine gives (1−E cos ΩT)/Ω, uniformly
close to the static integral. There is no frequency adjustment of
the initial wait or reference window.

## What the finite pulses predict

At spacing h use remaining times (j+1/2)h, up to 120 actions. For a
given integer wait T the static sum of midpoint sines times h is
h(1−cos ΩT)/(2 sin(Ωh/2)). Sum the rising series geometrically.
Dividing by the static sum with the mean cosine set to zero gives

    L = cosh(sh/2) sin²(Ωh/2) / (sin²(Ωh/2) + sinh²(sh/2)).

For these grids 0 < L < 1 and L increases with Ω. The omitted rising
tail in the sine sum has magnitude at most exp(−120s)/s by the
midpoint bound for a decreasing convex exponential. [bound.py](bound.py)
encloses cosine and hyperbolic cosine by rational polynomials through
degree eight, using 2|t|⁹/9! < 10⁻¹⁴ for the needed arguments.
All width roots use integer square roots with outward rounding.

The following estimates bound finite departures from L. They apply
to the model expectations with the stated counter resolutions. They
do not certify a sample size or the floating-point eigensolver.

* Write D for the skew rotation of the unperturbed polarization and V
  for its change when A writes. Their norms are Ω and a/3. For one
  pulse of width w, the rotation is the product of the two exterior
  rotations of duration (h−w)/2 and the middle rotation generated by
  D+V for w. Its first derivative in w has the same exterior factors
  and the middle factor replaced by half its anticommutator with V.
  Its jth derivative has norm at most (a/3) 3^(j−1), by the product
  rule and 2Ω+a/3 < 3. With w=εhf the sum over pulses of jth
  derivative bounds in ε is at most a A q^(j−1), with A=20 and q=3/16.
  Indeed Σhf ≤ 60 for either envelope and hf ≤ 1/16. The fourth
  derivative of the product is bounded by
  A⁴+6A³q+7A²q²+Aq³ < 180000. The combination
  (G(ε)−6G(ε/2)+8G(ε/4))/3 cancels the first two powers in gain,
  leaving at most (3/2)180000(5/8)/(24·2000³) for ε=1/2000,
  since a unit z change gives 3/(2ε) in absolute gain.
* For each ideal w the [controller check](measure.py) bounds the
  bright error by 0.8 division at 10²⁴ divisions. It independently
  computes the envelope to 50 decimal digits and uses w²/4−w⁴/48.
  The omitted term is at most 10²⁴ w⁶/1440 < 10⁻⁶ division and there
  are at most 3840 multiplicative steps. A nonzero count requires
  an ideal brightness above 0.30 division, so the decoded width is
  at most 2w. The sine difference formula bounds its absolute error
  by min(w,(1.8·10⁻¹²)²/w) on w ≤ 1/32000. Sum the two geometric
  tails on either side of 1.8·10⁻¹², each with ratio at most
  exp(−1/64) ≤ 64/65, or directly sum the rational static bounds.
  The summed duration error divided by ε is below 2·10⁻⁶. The first
  derivative bound and absolute extrapolation weights summing to 5
  imply less than 5·10⁻⁶ a in gain.
* The mean launch error contributes at most 30·10⁻⁷ a in the weak
  derivative by the same first derivative bound. The common blank
  cancels the undriven motion. The small residual cosine in the
  reference, the rising tail and price rounding together contribute
  less than 2·10⁻⁷ a. The price contribution alone is bounded by
  5·9·8000·10⁻¹³, with a ≥ 1/2.

The total absolute excess error is below 11·10⁻⁶ a on each arm. The
ideal midpoint static excess is at least a/(2·1.2⁴), so the ratio
error is below 10⁻⁴. The [reader](read.py) carries this allowance
in both directions before testing the sides of half.
