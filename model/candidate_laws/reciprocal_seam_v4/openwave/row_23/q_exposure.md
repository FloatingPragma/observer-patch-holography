# How much exchange occurred during one field visit?

**2a · An AB hop count and two contrasts on one disjoint electric link
determine the signed exchange angle G.** They need no fit of detuning
or detector gain. This prediction uses the [proposed split action](../joint_field/ACTION.md).
The [registered release](../../SPEC.md#the-local-comparison) gives the
comparison value π/4 on its tree. It leaves the joint live visit open.

[Calculated readings](q_exposure.json) · [Replay](q_exposure.py) ·
[Independent generator derivative and controls](test_q_exposure.py)

## The observer comparison

Use the [four sharp Q outcomes](../row_26/q_release.md) on the DE
background, Level 202 r3000, shot 0, seed 2026120202, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Count field records from closure. After record one apply the
[opposed pulse](../row_26/q_live_ruler.md), its reverse or neither.
Keep the stocks parked through record two. For the next visit only,
supply a joint electric and exchange generator on A→B
(1597177764→1597177784), then the free magnetic shear.

Take fresh copies within each word and drive. Call the incident order
0 and the full exchanged order 1, including its translated electric
field. The jump J at A in thirds is +4 on AD, AC and −4 on BD, BC.

* Start in 0. Count the fraction p switching order at exit.
* Prepare (0 + iσ 1)/√2 in this translated basis for signs σ = ±1.
  A supplied [exchange sign measurement](../repair_comparison/ties.md)
  on 0 followed by a quarter phase on 1 suffices. Retain both signs.
  Independently add a circulation of sign c = ±1 on face Q (12)
  immediately before the joint factor. This leaves AB untouched.
* On the latter copies the team at 1597177737→1597177414 (M to
  face 10) reads the outgoing electric mean. Let R and C be half the
  plus-minus differences on σ and c, averaging the other sign equally.

The four electric entries in the receipt use rows σ and columns c,
positive first. The fourth entry checks that the two sign contrasts
add. The three corners alone suffice if additivity is assumed.

## Why detuning cancels

For each incident electric value x the traceless generator is
[−d,−G; −G,d], with d = χJ(x+J/2) and χ = 1/108 in the proposal.
Write ω² = d²+G² and sinc z = sin(z)/z. The sharp final hop is
pₓ = G² sinc² ω. At exposure fraction t the second population on the
phase arm is ½ + σ G sin(2ωt)/(2ω). Its integral from zero to one is

    Tσ = ½ + σ pₓ/(2G).

No interior measurement occurs. The [electric derivative](../joint_field/FIRST.md)
weights the outward signal by this integral. Relative to a parked
order 0 the instantaneous AB source is J times the second population.
The direct final jump misses the disjoint receiver. The field response
per unit integrated source is −1/18 since both directed links border
M of weight two. A unit Q circulation has gain +1/9 since Q shares two
links with M. Thus for any common nonzero multiplier k on both gains,

    R = −k J p/(36G),       C = k/9,       G = −J p C/(4R).

The formula holds for either sign of G and needs p and C nonzero.
It uses the same constant G and incident electric distribution in the
sharp and phase copies. Arbitrary earlier kicks or shifts of x can be
correlated with the word. They must precede the choice of controls.
A common additive baseline cancels. A late AB phase exp(−iπE/J)
instead reverses σ without changing p. An unread order measurement
erases the required coherence. Neither is an allowed nuisance here.

## What the phase arm buys

Sharp final and integrated populations alone can agree at different
angles. Mix detunings giving ω = π/2, π, 2π. At G = π/4 give those
lines probabilities (1/4,5/12,1/3), at G = π/3 use
(27/192,17/192,148/192). Both give p = 1/16 and integrated population
3/64 since the latter on each line is G²/(2ω²). The two R/C ratios
differ. Without C, an unknown gain proportional to G across the two
alternatives could match R as well as p. These spectral lines are controls. The two triangles of
population pairs contain the common target strictly inside, so positive
mixtures persist under small continuous broadening. The tests also
solve for the weights with electric width three and the same mean −2.
The example permits different unknown distributions between candidate
models.

## Precision and clocks

The twelve numerical trials use registered field means and a supplied
Gaussian electric width three in thirds. On AD without a pilot,
p = .49762432, R = −.07039944, C = 1/9. All twelve recover π/4.
For a separate [displaced c5 reference](../joint_field/FIRST.md)
with the [complete chart bound](../row_26/q_generator.md)
0 ≤ D ≤ 4I/3, the AB diagonal of D is 1/6. Spectral averaging gives
Var x ≤ 27 √[(1/6)/(1−1/3)] = 13.5. At the nominal angle the
[sinc bound](../joint_field/PROTECTED.md) gives

    ½ ≥ p ≥ ½ − (π²/48) [13.5 + (1 + 247/162)²]/27² > .49439.

Here 1 + 247/162 bounds |mean x + J/2| on these drives. With unit gain
|R| > .06994. Absolute errors ε = 10⁻⁵ per electric mean and hop rate
then cost at most ε(1/9 + ½ + ε + π/4)/(.06994−ε) < .000200 radians.
This is a design bound. It includes no phase preparation error.

**2b · Compare exposures before assigning duration.** If the electric
and magnetic shear strengths change by factors a,b and detector gain
is fixed, C changes by ab. Suppose one positive duration factor τ
multiplies both shears and a common exchange rate. Then two conditions
must give C₂/C₁ = (G₂/G₁)². Halving exchange alone fails this check.
The factors (1,1/4) and (1/2,1/2) agree in C and can share G despite
different sharp hop rates. The ratio test alone cannot force common
rates or calibrate these appointments in seconds.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.q_exposure`
from the repository root.
