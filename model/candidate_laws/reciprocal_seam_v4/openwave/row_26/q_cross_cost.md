# The compensated turn tests the relative clock too

**2a · Three AB returns and two signed prices require a relative scale
of at least 1.14975064** if positive continuous oscillators pay the same
field cost and there is no missing mixed work. Rescaling the two clocks
together leaves the discrepancy intact. One additional circulation
tests the combined price directly.

[Exact checks](test_q_cross_cost.py) · [Drive table](q_shape.md) ·
[Clock and pulse](q_clock_cost.md) · [Longer scalar test](q_seven.md)

Use the same fresh Level 202 r3000 trials, release `20261203-electric-seams-v1`,
seed 2026120202, shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Start on sharp AD. A and B are 1597177764 and 1597177784. In one
arm hold charges and read the responses to opposite calibrated AB
phases on the next three continuing field records. In the other,
park the field, vary the electric circulation, and compare the hop
and full exchange sign on separate copies after one AB visit.
All differences below are relative to the unmarked preparation.

## Two readings constrain one quadratic

Write T for the field step, X = 2I−T−T⁻¹, u for unit electric AB
and b for the pulse displacement per radian. In the registered map
the following identities hold with μ = 19/27,

    b = 54(I−T⁻¹)u,    L = 18Xu,    Γ = 486(X−μI)Xu.

Require them on **every costed contribution**, including any additional
modes. Matching scalar responses does not establish this premise.
For a T-invariant symmetric quadratic q measured in action units per
field interval, T⁻¹ is the adjoint in the pairing. Hence

    B = 2q(b,b) = 81 d̃_L,
    Bₓ = 2q(b,Xb) = 2·54² q(u,X²u) = 3(d̃_Γ + 19 d̃_L).

Here d̃_v = 4q(u,v) is the mixed half price for a +4 exchange.
The measured changes d_L=1/9 and d_Γ=0 give d̃_v=λd_v+δ_v
if λ converts a material interval to field units and δ accounts
for a missing mixed payment. For one physical energy and action unit,
λ is field duration divided by visit duration. This comparison
requires calibrated phases and the same λ for both added fields.

## Bound, including arbitrary windings

On the [positive oscillator hypothesis](q_clock_cost.md) put
x=2−2cos ω. A mode of weight w contributes w sin(nω) to Kₙ and
wxω to Bₓ. A free response contributes zero to Bₓ. The measured
K=(9,35/3,175/27) give the signed moments

    M₁ = 2K₁−K₂ = 19/3,       M₂ = 5K₁−4K₂+K₃ = 130/27.

Let f(x)=arccos(1−x/2)/√(x−x²/4) with f(0)=1. Its tangent a+cx
at z=M₂/M₁=130/171 is nonnegative and lies below f by the integral
in the clock test. Even when sin ω is negative,
xω ≥ x(a+cx) sin ω. Summing gives

    Bₓ ≥ M₁ f(z) > 7.28175408,
    δ_Γ + 19 δ_L ≥ (19/9)[f(z)−λ].

At equal scales the missing combination exceeds .31614 radians.
With zero mixed corrections λ ≥ f(z). An independent upper bound
below this value would exclude even arbitrary windings.

## What a frequency bound decides

If **actual** frequencies stay strictly below π, normalize the
first responses by nine, including any free part at zero. This gives
a probability law with mean μ and variance V=29/729. The gain requires
λ=B/9=mean f. The [shape test](q_shape.md) already excludes the joint
fit since Bₓ−μB ≥ 9V/6 > 0 by the divided differences of f.
An additional exact π mode gives zero sine response and adds a
nonnegative contribution to this difference. The upper bounds below
require the stated support caps on all modes.

One can also give separate clock limits. For x≤c set t=μ−V/(c−μ)
and p=V/[(c−μ)²+V]. The quadratic matching f and its slope at t and
f at c majorizes f on [0,c], since the interpolation error has sign
(x−t)²(x−c) by f‴>0. Masses 1−p,p at t,c match both moments. Thus
λ≤(1−p)f(t)+p f(c), below **1.139025** for c=1 and **1.139309** for
c=4/3. These bounds are sharp with the gain alone. A cap on the
sampled eigenphase leaves extra full turns untested.

**Sharp scalar limit with windings.** For the three lags take positive
nodes h→0⁺ and k=μ+V/(μ−h) with the same mean and variance. Put
θ=arccos(1−h/2). Shift a fraction

    [f(k)−f(h)] sin θ / (2π)

of the low oscillator weight from θ to θ+2π. All integer returns of
this fit survive. Both nodes now cost f(k) per first response, so
Bₓ=μB and λ=f(k) approaches f(z). Even the x²-weighted cost
2q(b,X²b) agrees with λM₂. The latter moment also equals
54 u·X³u by the [measured electric moments](q_shape.json).
In general, for any finite set of positive nodes in (0,4/3]
the same split at each node up to the largest f gives that common
ratio for **every polynomial weighting** of those same moments.
This alternative needs independently divisible strength on different
lifts of one phase. It fits scalar comparisons only. It neither proves
that the registered field has those modes nor predicts later moments
from the first three. The lower bound needs no such splitting.

## Direct mixed-price control

The [test](test_q_cross_cost.py) applies the integer circulation
J=(Γ+19L)/3=162X²u directly. AB starts at −2 and becomes 17 before
the visit. Hop and odd rates .419534 and .124105 give d_J=19/27,
as the two separate controls predict. BD and BC reverse its sign.
As Bₓ=9d̃_J, at equal scales the missing half price exceeds .10538.

With .001 absolute error per signed mean and per probability, exact
g=π/4, pulse strength 1/6 and turns, the first 19 terms of the
positive f series give a tangent with lag coefficient sum in absolute
value below 5.251. The lower bound loses under .006·5.251. The
two measured detunings together cost less than .00515 in d_J.
The equal-scale gap remains above .0967, or λ must exceed 1.136
with no other cost. These are design tolerances. Neither physical
clock transfer nor the controller's work follows from this calculation.
