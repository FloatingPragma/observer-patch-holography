# The radial clock as a cubic in accumulated work

## What the measurements would determine

Use the [static spherical vacuum branch](../../../parity_lapse/README.md)
on the entire annulus of observations. In light units put

    F(r) = 1 − 2M/r − Λr²/3 > 0,
    ds² = −F dt² + dr²/F + r² dΩ².

Allow unknown M of either sign. Use one stationary receiver with
dτ = q dt for a constant positive q. Require the same outward
radial route and negligible prompt delays. Subtract adjacent
half-return durations to measure ∫ q dr/F. Compare the reversible
work of separating charge between each consecutive pair of shells.
By the [Maxwell test](../README.md#why-the-upper-bound-suffices)
in the negligible-backreaction limit, each such work divided by
squared charge is proportional to the drop of 1/r. All prices
must be referred to a common energy convention. The proportionality
constant may be unknown.

Let v add up these positive readings from the first shell, in any
one unit. Then 1/r = α(V−v) for some α > 0 and V above the largest
v. The measured proper light times and the measured work widths obey

    Δτᵢ = ∫[vᵢ,vᵢ₊₁] dv/P(v),
    P(v) = b(V−v)² − 2Mαb(V−v)³ − Λ/(3αq),     b = α/q.

Indeed the advance in v per unit τ is F/(αq r²).
The zero of inverse radius V is the unique critical point of
P with positive second derivative, and P″(V) = 2b. These are
polynomial identities, requiring no real shell at infinity.

**Uniqueness.** Two positive cubics of degree at most three with
the same four integrals must agree. Otherwise the difference of
their reciprocals must change sign inside each interval. This
gives four distinct interior zeros of a polynomial of degree at
most three. The argument applies to unequal widths and times.
An admissible solution must exist as well. An optimizer failure
does not exclude one.

If the clock is on a shell of known work coordinate vₕ then
P(vₕ) = b q²(V−vₕ)². The [scalar proof](Price.lean) gives

    Λ = −3 P(V) P(vₕ) / (V−vₕ)².

A rescaling of all prices cancels. When the clock is on the first
shell, vₕ = 0. The first radius is 1/√(b P(0)) and the mass is
the cubic coefficient divided by 2b²q. With another clock the four
intervals determine Λ/q² = −3b P(V). One stationary shell-to-home
clock ratio suffices to recover q since F = P/[b(V−v)²]. Applying
the signed result to an absolute cosmological term also requires
a physical time unit and the [same stress reference](../../../volume_readout/VACUUM.md).
No home normalization is needed to exclude a comparison.

[Five numerical controls](controls.json) include a flat annulus,
both signs of Λ and both signs of M. The [inverse](invert.py) takes
four time differences and five work widths, withholding the last
time. An independent forward integration in areal radius supplies
the data. The inverse uses only the first four widths to reconstruct
P by quadrature and Newton iteration. It checks positivity, verifies
the four integrals separately and uses the fifth width to predict
the last time. It recovers the parameters and that time within
10⁻⁸ on these examples. The fifth interval checks the extrapolated
static domain. This numerical tolerance is specific to the controls.

## Why neither timed launch fits this branch

Set one common clock unit per comparison for the [two tested
launches](README.md). The first three intervals take one unit
each. The fourth takes two. Put the origin of v at the first
timed surface. In the reciprocal-work units of the experiment,
the first three widths are 1/mᵢ. Let a be their sum and let b₄
be the fourth endpoint. The measured bound gives b₄−a > 1/15.

First construct a positive reference quadratic P₀ with the same
first three time integrals. For the first port the widths are
1/12, 1/20 and 1/30. Then a = 1/6 and

    P₀(v) = (1/3−v)².

Its inverse integrates by differences of 1/(1/3−v). For the
second port the widths are 1/5, 1/15 and 1/28. Then a = 127/420 and

    P₀(v) = (h/L) [(94/255−v)²+L²],
    L = 2√86/255,      h = arctan √(2/43).

Its integral clock is arctan[(v−94/255)/L] divided by h. The
arctangent difference formula gives h on each of the first three
intervals before division, with no angle wrap. The reference
fourth widths are 1/24 and 1935/45388 respectively, as can
also be checked by the [equal-time recurrence](../layers/README.md)
on two successive single intervals in series.

If P differs from P₀, the first three integrals give one root rᵢ
inside each of the first three intervals. Hence

    P−P₀ = η Q,      Q(v) = ∏ᵢ(v−rᵢ).

The sign of η is the sign of M. At nonpositive M the admissible
P is at most P₀ above a, including the identical case. In two
time units the fourth width cannot exceed the reference width.
Both reference widths are too small.

For positive M, Q″ > 0 above a. Thus P″ > 0 there, and P′ must
be strictly negative through b₄ because P′(V) = 0 for V > b₄.
On the second port, b₄ > 127/420+1/15 > 94/255, where both
P₀′ and Q′ are positive. That is impossible.

On the first port P′(b₄) < 0 gives

    η Q′(b₄) < 2(1/3−b₄) < 1/5,
    Q′(b₄)/Q(a) ≥ Q′(a)/Q(a) > 6+12+30 = 48.

The second bound uses the locations of the three roots. Thus
P(a) < 1/36+1/240. Since P is decreasing, the fourth width
is at most 2P(a) < 23/360 < 1/15. This also contradicts the
measured bound. [Lean](Price.lean) checks the scalar inequalities
given the interior roots, slope and time bounds above.

The contradiction is conditional on treating the measured
comparisons as these radial clocks and spherical works. It holds
even allowing different global clock and work gains between
launches. It rules out this interpretation of the prepared
instrument. It does not pick a cosmological constant.
