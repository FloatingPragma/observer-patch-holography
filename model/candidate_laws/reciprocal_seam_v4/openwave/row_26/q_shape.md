# A change around AB that leaves AB itself untouched
**2a · One extra circulation tests an entire class of field energies.**
The two holders see no change of the energy difference driving their
exchange. At the [calibrated unit](q_action.md) the principal field
generator would require a change of at least **29/1458 radians** in
the half difference. A second setting calibrates the scale. If all
changes of this field price are paid at the material contact, the two
tests force the centred price on the oscillating modes excited from AB
among monotone spectral prices. A payment elsewhere can change this
conclusion.

[Recorded settings](q_shape.json) · [Replay](q_shape.py) ·
[Controls](test_q_shape.py) · [Covariance proof](QShape.lean) ·
[General quadratic ambiguity](q_quadratic.md) · [Independent load test](q_load.md) ·
[Combined circulation](q_cross_cost.md) · [Payments during one write](q_strokes.md)

## Two records design the test

Use fresh copies of the [Q release](q_release.md), Level 202 r3000,
release `20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Hold stocks fixed after sharp closure. E is electric flux in thirds,
with one orientation counted per link. Difference the BD and AD
electric histories and divide by four. The result at closure is the
unit vector e on A→B, 1597177764→1597177784. With zero initial magnetic
flux, the next two free writes w₁,w₂ give

    x = e−w₁ = D e,       y = w₂−3w₁+2e = D²e.

Here D is the [free recurrence matrix](q_generator.md). AB and the
other affected links give m₁=e·x=1/6, m₂=x·x=19/162,
m₃=x·y=65/729. With μ=m₂/m₁=19/27, prepare

    Γ = 486(y−μx),            L = 18x.

Both are integer sums of oriented face turns. Γ changes 49 links
but e·Γ=0. L changes AB by three. The [receipt](q_shape.json) gives
each turn by a directed link on its face. Both additions preserve all
Gauss sums. These settings use exact simulated readings. Rounding an
uncertain history into an integer drive would require checking the
applied turns independently.

## One local visit per copy

Start again on the sharp material orders with one of the prescribed
electric additions. Hold all spectators and the transverse field.
Start a fresh release on AB only. At one continuing visit record the
hop frequency P and, on separate copies, the odd frequency O of the
complete exchange including flux. For the calibrated exchange g=π/4
the [two-order comparison](q_action.md) gives the signed half
difference d=g(½−O)/P. The two detectors have different jobs. A hop
probability alone loses the sign.

| Added field | AB on AD | P | O | d |
| --- | ---: | ---: | ---: | ---: |
| None | −2 | .500000 | .500000 | 0 |
| Γ | −2 | .500000 | .500000 | 0 |
| L | 1 | .497856 | .429568 | 1/9 |
| One turn on face 18 | −2 | .500000 | .500000 | 0 |

AC repeats AD. On BD and BC the change of electric flux is −4
instead of +4 and the L detuning reverses. There is no selection
by hop or sign. The setup and sharp inputs are supplied. The
registered material dynamics set the electric price on AB.

## What the zero result forces

Assume the zero-magnetic field energy is χ Eᵀ f(D) E on moving
modes, χ=1/108, with a separate static block. Assume that **changes
with the added circulation** in the half cost of a +4 exchange agree
with the measured changes in d. Any other contribution must have
the same difference in both arms. In particular this test cannot
decide the energy of a static charge or a fixed boundary offset.

For added field c the predicted change is 4χ eᵀ f(D)c. Let λᵢ be
the distinct positive eigenvalues seen at AB and wᵢ = λᵢ‖Πᵢe‖²,
where Πᵢ is the spectral projection. The weights sum to m₁.
The Γ result divided by 4χ·486 is

    Σᵢ wᵢ (λᵢ−μ) f(λᵢ)
      = Σᵢⱼ wᵢ wⱼ (λᵢ−λⱼ)(f(λᵢ)−f(λⱼ)) / (2m₁).

For a monotone function every summand on the right has the same
weak sign. The measured zero forces equality of all visible values.
The L result then gives the common value one. If f(0)=1 and
monotonicity through zero are independently known, L alone suffices.
[Lean](QShape.lean) checks the weighted identity, constancy and the
lower bound given the moments and a bound on divided differences.

For the principal generator the [integral formula](q_generator.md)
has divided differences at least ∫₀¹ u(1−u) du = 1/6. Hence

    δd ≥ 4χ·486 (m₃−μm₂)/6 = 29/1458 ≈ .01989.

With absolute errors .001 per P and O around each zero-detuning
setting, the observed difference is bounded by 2g·.001/.499 < .00315.
This uses the exact calibrated g and drives. The full energy change
is twice the half difference. The registered field and material
intervals are separate. Transfer of the price, including any joining
cost, is the physical premise still to establish.

## A positive alternative that passes both tests

Drop monotonicity. Use f(z)=1+3r(z), with r monic of degree five
and r(0)=0. Require r(D)e to be orthogonal to x, y and the AD and
AC launch fields with their AB entries removed. The latter two
are the midpoints of each forward and reverse exchange. These four
linear equations leave the absolute detunings on **all four** starts
unchanged at baseline, Γ and L. The [exact coefficients and checks](q_shape.json)
give Bernstein coefficients of f greater than .19 on [0,4/3].
The nonnegative Bernstein basis sums to one there. Weighting each
conserved oscillator energy by f therefore gives another positive
price with identical free evolution.

The extra turn on face 18, starting at 1597177768→1597177780,
misses both AB holders. It changes the alternative's AD detuning
by .00026108. Absolute errors below .00005 per P and O separate it
from zero at the stated calibration. This excludes that alternative
under the same transfer hypothesis. No finite set of these particular
readings establishes monotonicity on unseen modes, physical stress
in a volume or a clock conversion.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_shape`
from the repository root.
