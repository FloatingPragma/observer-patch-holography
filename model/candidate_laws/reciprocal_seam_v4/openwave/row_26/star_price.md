# Measuring the electric price of a silent source

**2a · One exterior receiver can infer the mean initial electric
energy for any fixed mixture of eight charge patterns.** Leave the
stocks still and the receiver never sees a field difference. Release two
contacts on fresh copies and three count means suffice. For an equal
mixture the inferred price is **5/144** in the model's units. The same
readings predict .620348 transfers per trial at a held third visit.

[Passive comparison](silent_stars.md) · [Calculation](star_price.py) ·
[Record](star_price.json) · [Controls and precision](test_star_price.py) · [Finite proof](StarPrice.lean)

## What P reads

Use the [eleven homes](../ELEVEN_HOMES.md) of Level 202 r3000, release
`20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups with supplied preparations and stops.

A star is a lower single at a three-contact centre, a positive single
at each neighbour and electric value −1 outwards on each arm, in thirds.
Use the empty pattern, A, B, D, E, AD, AE or BE. Set the other sites
vacant, other links and magnetics zero. Each double consists of two
disjoint stars. The initial field is a gradient, so free field writes
alone preserve it. Each star contributes three electric squares.

On every trial park the faces. First release AB alone, then DE alone.
Count n continuing visits at each pair and sharply record the final
placement and its electric write. Retain every outcome. The registered
[release](../../SPEC.md) decides the changes. No whole exchange is
booked. Use n = 1, 2 and 3 on fresh copies, and a fourth programme
with n = 2 and an unread placement measurement after each pair's first
visit. The two contacts are disjoint, so the first result leaves the
second contact's flux and stocks unchanged.

Freeze the terminal placements and resume the field alone. At the
second field write P (1597177765 → 1597177786) reads the signed
electric value. Direct propagation gives

    162 P₂ = 39 j_AB − j_DE.

The [independent calibration](../row_27/rail_match.md) also gives
these coefficients by subtracting the held leaf readings on each
contact. A transfer out of A, B, D or E contributes respectively
156, −156, −4 or 4 to this code. Empty contributes zero. AD, AE
and BE transferring both contribute 152, 160 and −152. Thus P knows
the subset of **hits**, including multiplicity, without receiving the
terminal placement labels. Absolute error below 1/81 on P₂ suffices
with the stated zero and gain. A missed transfer and an absent star
can coincide in one trial.

## From three means to the price

Let μ be the unknown mean number of stars. Write g for the exchange
angle and χ for the electric price per square on the same visit scale.
At either exposed star the link changes from ±1 to ∓3. The half price
difference is d = 4χ. With w² = g² + d², p = (g sin(w)/w)² and
s = sin²(w), the two-visit hop probability is 4p(1−s). The unread
mark leaves just the two alternatives of moving once, giving 2p(1−p).
Consequently the mean counts, including all zeros, satisfy

    H₁ = μp,    H₂ = 4μp(1−s),    M = 2μp(1−p).
    p = 1−M/(2H₁),    μ = H₁/p,    s = 1−H₂/(4H₁).
    w = asin √s,    g = w√(p/s),    d = w√(1−p/s).
    Initial mean electric price = 3μd/4.
    Held H₃ = H₁(3−4s)².

The [finite proof](StarPrice.lean) recovers p, μ and s for H₁>0.
The short branch fixes w. From p = s g²/w² and w² = g² + d²
one gets d²s = (s−p)w². The positive branch fixes d and the initial
electric price. The triple-angle identity gives the held prediction,
with g/w as the prefactor in `third`.

Here g and χ are positive and 0 < w < π/2. Without the phase branch
the pulse counts do not select the absolute price scale. If H₁ = 0
exactly, this family is empty and no gate rate is recovered.
On the equal mixture H₁, H₂, M are .624702, 1.247223, .625000.
The inversion gives μ = 1.25, g = π/4 and d = 1/27. At that point
±10⁻⁶ per measured mean bounds errors in μ by .000007 and in electric
price by .00005. These are detector requirements. The inverse becomes
ill-conditioned near zero signal.

Once p is known, the one-visit histogram itself fixes the mixture.
For observed hit subset T and true star subset S the probability is
zero unless T is contained in S, then p^|T| (1−p)^(|S|−|T|).
Solve in decreasing subset size since all diagonal entries are positive.
If an unknown quarter of attempts reports zero regardless of the
result, the entire record instead matches a mixture diluted by a
quarter with empty. This preserves g and d and lowers the inferred
energy by a quarter. Independent detection efficiency matters.

**2b · Interpretation.** For an occupied probe the gain in mean
electric price at one visit is 8χp. The exchange contribution changes
by g(2o−1) = −8χp, with o the exchange-odd probability just before
the terminal read. That independent sign check is unnecessary for
the inversion. The result uses a specified electric price law and
the silent preparations. A constant cost per conserved stock escapes
the comparison. The inference fixes neither rest energy nor how the
inferred source changes clocks, motion or light at larger radii.

Replay with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.star_price`.
