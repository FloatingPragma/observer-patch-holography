# What pressure would the two tag measurements require?

**Even a small allowance for tension leaves an incompatibility.** Interpreting
the long contrast as inverse area and the repeated signals as clocks would
force a negative radial term somewhere inside the proposed ball. One can
test the size of this term with two local directions. The v4 records
establish neither the geometric interpretation nor the pressure.

[Calculation](clock_source.py) · [Inputs and margins](clock_source.json) ·
[Controls](test_clock_source.py) · [Clock and volume hypotheses](lapse_volume.md)

Use the same Level 1 simulated follow-up on 0, 16 and 12, seed 2026120113,
release `20261203-electric-seams-v1`, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
Keep all assumptions behind the [two matched sends](../row_27/tag_intervals.md)
and each volume estimate separately. Assume a regular static spherical ball,
increasing area radius and **nondecreasing** lapse throughout. Just a minimum
at the centre does not justify the variation bound below. No exterior,
surface compactness or sign of the enclosed mass is used.

Write x=r/R, f=(dr/dℓ)²>0, A=N/N(0), z=A(1)≤129/128,
I=∫₀¹ 3x²/√f dx. Let u and v be R² times the rest and radial Einstein
components in a static orthonormal frame. Choose n>1 and test v≥−u/n.

| Proposed calibration | I at least | n | I below if the test holds | Required somewhere |
|---|---:|---:|---:|---:|
| [Long reciprocal contrast](prompt_balance.md) | 1.22895 | 25 | 1.20014 | x²(v+u/25) < −.04449 |
| [Ceiling](finite_surplus.md) with supplied ηA★≈.61301115 and no extra slack | 1.11968 | 50 | 1.11400 | x²(v+u/50) < −.00992 |

These are separate consequences of the proposed readings. For a nonnegative
density and the zero-background Einstein calibration they require inward
tension greater than 4% or 2% of the local energy density, respectively.
The chosen fractions test two particular thresholds.

## Derivation with an error allowance

Put p=n−1. Allow x²(v+u/n)≥−ε p/n throughout, with 0≤ε<1.
The [radial identities](../row_27/exterior.md#what-two-directions-give)
give x²u=1−f−xf′ and x²v=f−1+2xf A′/A. Thus

    (f A^(−2n) x^(−p))′ = −x^(−p−1) A^(−2n) [p + n x²(v+u/n)].

Integrate from x to 1 and drop the positive rim term. At 0<x<1 this gives

    f(x) ≥ (1−ε)(1−x^p) Eₓ[(A(x)/A(s))^(2n)],

where Eₓ averages over x<s<1 with density p x^p s^(−p−1)/(1−x^p).
By convexity of the inverse square root and A(x)≥1, setting H=A^n gives

    √(1−ε)/√f(x) ≤ [1 + Eₓ(H(s)−H(x))]/√(1−x^p).

Integrate against 3x² dx. The constant term is at most 1+6 log(2)/p.
Indeed subtract 1 first, put r=x^p, bound r^(3/p) by 1 and use
∫₀¹[(1−r)^(−1/2)−1] dr/r = 2 log 2.

The increment term sums each nonnegative increase dH(t) with weight

    K(t) = (t^(−p)−1) ∫₀ᵗ 3x^(p+2) (1−x^p)^(−3/2) dx
         ≤ (6/p) √(1−t^p)/(1+√(1−t^p)) ≤ 3/p.

Use the same substitution and bound r^(3/p) by 1 again. This is where
the clock variation enters only once. Consequently

    √(1−ε) I ≤ B = 1 + (3/p) [2 log 2 + z^n − 1].

For I>B the supremum of −x²(v+u/n) must therefore be at least
(p/n)[1−(B/I)²]. The calculation uses rational bounds, including
2 log 2 < 1.3863, and rounds the input volume limits down.

## A directional check and controls

With zero radial flux the [radial boost](directions.md) at Lorentz factor
2 gives b=4u+3v. Thus x²[b−(4−3/n)u] must fall below −.13347 or −.02976
somewhere. Use the average of opposite boosts to cancel a mixed term.
For a common matched ball coefficient C and area gain η, the
[regional balances](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1198)
estimate each contraction by R²[Λ+s/(ηC)] from the bulk entropy slope s
if area calibration and stationarity hold. Each error is bounded by
R²(e_area+e_stationary/η)/C before parameter uncertainty. Propagate errors
with the absolute coefficients above. The Λ contribution does not cancel.
Identification with an independently priced matter source also needs the
bulk stress relation. A finite exclusion needs bounds throughout the
interior, including interpolation, junctions and all systematic errors.
The two tags alone do not give this survey.

As an interior control take constant lapse and f=1−d x^p for 0<d<1.
Then x²u=(p+1)d x^p and x²v=−d x^p, exactly saturating the fractional
pressure condition. Changing p to 4 at d=.8 gives I>1.22895 at z=1
despite u+v≥0. The [matched positive-mass control](lapse_volume.md#same-volume-and-clock-different-gravitational-pulls)
also exceeds both required tension margins at x=.8. Radial null convergence
alone cannot exclude the calibration.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.clock_source"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_clock_source"
~~~
