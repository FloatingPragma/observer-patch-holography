# Three field records bound the cost of a clock that runs between them

**2a · The contact pays too little for one proposed continuous description.**
Two returns already separate the measured prices. Three show that a
positive linear oscillator realization needs at least **.01540 radians**
extra in the contact's half-difference units. This tests one common
clock, a calibrated pulse and the identification of two kinds of work.
It does not require an absolute time in seconds.

[Readings](q_clock_cost.json) · [Calculation](q_clock_cost.py) ·
[Independent tests](test_q_clock_cost.py) · [Contact drive](q_shape.md) ·
[Paired pulses](q_load.md) · [Seven to nine returns](q_seven.md) ·
[Clock ratio](q_cross_cost.md) · [Two positive generators](q_strokes.md)

Use the Level 202 r3000 follow-up, release `20261203-electric-seams-v1`,
seed 2026120202, shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
A and B are 1597177764 and 1597177784. Prepare AD at sharp closure.
On fresh copies use the following measurements.

* Hold the stocks. Apply opposite calibrated electric phases ±s on
  AB, s=1/6. At each of the first three continuing free field writes
  compare the minus mean less the plus mean, divided by 2s.
  The responses K₁,K₂,K₃ are 9, 35/3, 175/27. Use matched
  displacements and the [declared quantization](q_action.md).
* Park the field. At one AB visit compare the hop and odd rates on AD
  with and without the gain circulation L. The change d of the signed
  half-detuning is 1/9. All four closure words test the sign rule.
  The arms share the declared action units. Agreement on the cost of
  the two displacements is the hypothesis being tested.

## Why these readings can be compared

Let T be the free step in electric and normalized magnetic coordinates
of [the field action](rail_work.md), u a unit electric increment on AB
and b the displacement per unit phase. Direct substitution gives

    b = −54(T⁻¹−I)u,       (L,0) = 18(2I−T−T⁻¹)u.

For any real symmetric bilinear energy q preserved by T, expansion
gives q(b,b)=162 q(u,(L,0)). The mixed half difference of q(z,z) for a
+4 transfer and L is 4q(u,(L,0)), independent of z. Write d+δ for
that **field** difference. Thus in one field interval the required
pulse cost in these units is

    B = 2q(b,b) = 81(d+δ).

Here δ allows a mixed cost missing from the material reading.
Costs depending only on one drive cancel. The formula assumes the
same vectors and quadratic energy on both experiments, including
any hidden contribution associated with them. A reconstruction
that only reproduces the scalar returns need not preserve those
vector identities. Nor must the comparison clock run at that rate.

## The shortest test of a positive oscillator description

Suppose a stationary linear reconstruction has canonically conjugate
pulse and readout for the same linear observable. Each positive harmonic
mode contributes w sin(nω) to Kₙ and wω to B. To see this, write its
Hamiltonian in one interval as ω(Q²+P²)/2 and its observable as aQ+bP.
The phase impulse translates the conjugate quadrature. After rotation
through nω the signed response is (a²+b²) sin(nω), and twice the energy
per squared pulse is (a²+b²)ω. Thus w≥0. A free component can add cn
to Kₙ and c to B, c≥0. Allow arbitrary frequencies including aliases.

Since ω≥sin ω, B≥K₁. Equality requires a pure free response, which
would give K₂=18. The observed K₂=35/3 therefore excludes B=81d=9.
This is a test of a positive continuous generator with the shared
work assignment. The centred discrete energy obeys the conservation
identity and does not have to generate that continuous rotation.

## How large is the discrepancy?

Set x=2−2cos ω. For a principal frequency in (0,π) the cost per unit
first response is

    f(x) = ω/sin ω = ∫₀¹ dt / [1−xt(1−t)].

A polynomial p with 0≤p(x)≤f(x) for 0≤x<4 gives
ω≥p(x) sin ω for **all** positive frequencies. If the sine is negative
the right side is nonpositive. Otherwise the principal frequency is
the smallest possible. At zero take p(0)≤1. The measured moments of
1,x,x² against the signed first responses are

    M₀=K₁,       M₁=2K₁−K₂,       M₂=5K₁−4K₂+K₃.

For two answers use the tangent at a=M₁/M₀=19/27. It is positive
on [0,4] by the integral, since each denominator has t(1−t)a<½.
The minimum B=9f(a)≈10.23068942 is attained by one mode there.
That mode predicts K₃=K₂²/K₁−K₁=496/81. The third record gives
**525/81**, ruling out every one-mode fit.

For three answers interpolate f at zero and match both value and
slope at b=M₂/M₁=130/171. For each t write z=t(1−t).
The quadratic interpolating 1/(1−zx) has constant one and remaining
coefficients z(1−2zb)/(1−zb)² and z²/(1−zb)². Both are positive.
The error is z³x(x−b)²/[(1−zx)(1−zb)²]≥0. Integration and the three
moments give the sharp bound

    B ≥ 9 [29 + 361 f(130/171)] / 390 ≈ 10.24753806.

Use first-response shares 29/390 on the free component and 361/390
on b to attain it. With strictly positive frequencies it is an
infimum. Put the lower node at h tending to zero and the other at
a+(29/729)/(a−h). Choose the two shares to give mean a. Their
variance is exactly 29/729 throughout, preserving all three records.

## Resolution and scope

The [calculation](q_clock_cost.py) interpolates the first 19 terms of
the positive series for f using rational arithmetic. Each truncation
still gives a lower polynomial by convexity of the powers for the
tangent and of xⁿ⁻¹ for the quadratic through zero. The next term
divided by 1−x/4 bounds the tail. The two nominal infima are enclosed
to widths below 10⁻¹³. With a fixed polynomial, errors in each lag
cost at most their size times the sum of absolute lag coefficients.

Allow .001 absolute error on each signed mean, hop and odd rate,
holding g=π/4, s=1/6 and the applied L exact. Each Kₙ can miss by .006.
The three-return cost is then at least 10.23578. In
d=g(½−O)/P differenced across the two launches, P exceeds .49 at
gain and equals ½ at baseline. The combined error is below .003415.
Consequently δ exceeds **.01184**. These are design tolerances
on simulated frequencies, with no statistical precision presumed.

**2a → 2b.** An independently measured mixed payment, a different
clock transfer or a failure of the common displacement premise can
account for the discrepancy. This bound concerns a driven field.
It assigns neither a rest energy to a catalogue line nor a gravitational
source to a region. The [two-pulse test](q_load.md) gives a way to
compare possible controllers.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_clock_cost`
from the repository root.
