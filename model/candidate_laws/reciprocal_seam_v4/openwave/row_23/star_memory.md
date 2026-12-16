# An exterior receiver tests the delayed charge transfer

**2a · Two terminal frequencies at P test every return delay reached by a neutral pair.**
A four-write reading first fixes the electric sign relative to exchange.
At six writes, agreement of two rates rules out any fixed extra unitary on
the two intermediate charge placements that would affect this launch.
One extra bin from a second launch tests that same unitary on both lines.
This conclusion assumes the calibrated entry and exit contacts. It requires
no interference analyser or observation in flight.

[Calculation](star_memory.py) · [Predictions](star_memory.json) · [Independent checks](test_star_memory.py)

## One preparation, different contacts

Use AD from the [silent-star experiment](../row_26/star_price.md) on Level 202
r3000, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Each of A and D holds a lower single with
three positive neighbours and outward electric values −1 in thirds.
The full preparation is neutral. Freeze the exterior and park the faces.

On separate copies P's first three count means with AB and DE isolated give
g = π/4 and |χ| = 1/108 by that experiment's short-branch inversion.
Take g positive. Here χ is the phase price per squared link reading per
continuing write. Simultaneous conjugation of both signs escapes the test.

Instead enrol ABCD together. Repeat BC then (AB, CD), priorities 40 then
42 and 43. Each period is two [local writes](../../SPEC.md) including waits.
Supply alignment, duration and fresh copies at each stop. No exchange is
booked. Sharply record final stocks and flux, freeze them and resume the
field. P (1597177765 → 1597177786) records its second field write.
For lower positions AD, AC, BD, BC, AB, CD the six codes 162 P₂ are
**0, −4, 156, 152, −8, 160**. Direct propagation with the registered
face chart gives these distinct bins. Absolute field error below 1/81
suffices with calibrated gain and zero. Include every zero.

## Eliminate the two intermediate placements

The active electric squares sum to 2, 10, 10, 18, 26, 26 respectively.
Subtract the common 2χ per write. Call the first four placements balanced,
one lower per half. In their order the outer turn is V ⊗ V. On AB and CD
the two outer exchanges do nothing and the phase is γ. Set

    T(d) = exp(−i [[g,−g],[−g,g+2d]])
    V = T(4χ),   γ = exp(−24iχ),   t = exp(−16iχ)
    W = exp(−8iχ) T(8χ) = [[a,b],[b,c]].

The central turn multiplies AD and BC by 1 and t and acts by W on
(AC, AB) and (BD, CD). Write U for central then outer. The AD return
at period two is **.116625** versus **.126510** for negative χ. At that
time a change confined to the intermediate pair after each outer turn
cannot yet affect AD.

Eliminating AB and CD before the next balanced return gives the exact
frequency kernel, with z marking one additional two-write delay,

    (V ⊗ V) diag(1,r(z),r(z),t),   r(z) = a + zγ b²/(1−zγ c).

Each extra period inside contributes γc. The expansion converges on
the unit circle since |c| < 1. The delayed part |r−a| is **.485944**
at z=1 and **.357626** at z=−1. After removing the outer turns, separate
diagonal phases on the halves would give r²/t = 1. The registered values
are .82591−.56381i and −.43582−.90003i. These are inferred coefficients
relative to the AD central phase. A common phase per period shifts the
spectral origin. The time-domain prediction for the held AD return at
periods four and five is **.428688 and .368043**. The replay compares the
delay sum with direct evolution of all six placements through period 16.

## Which part do the records certify?

Allow an arbitrary extra unitary S on AB, CD after every outer turn.
Let P₀ project onto the balanced placements, Q₀ = I−P₀, and x launch AD.
At period one Q₀Ux = 0. At two, Q₀U²x lies on the symmetric unit vector
e = (1,1)/√2. Reflection makes the antisymmetric component invisible
to AD and BC after the next turn. Thus their third-period amplitudes are

    A + α B,   A = (U P₀ U²x)_{AD,BC},   B = (U Q₀ U²x)_{AD,BC},
    α = ⟨e,S e⟩,    |α| ≤ 1.

The native rates are (.437372, .066536). Flipping both intermediate
phases gives (.027341, .530761) with all earlier rates unchanged.
Let Δ be native minus tested rates. For L with rows
(2 Re(conj(Aᵢ)Bᵢ), −2 Im(conj(Aᵢ)Bᵢ)), use the first row w of L⁻¹.

    w Δ = 1−Re α + (w |B|²)(1−|α|²)
    w ≈ (6.880842,1.769305),    w |B|² ≈ .538573.

Both terms are nonnegative. Equality implies S e = e. Induction now
gives the native answer at every subsequent stop since only the symmetric
line is reached. An arbitrary phase on the opposite line remains invisible.
This tests the symmetric restriction of the kernel, without identifying
its action on arbitrary launches. A later change in S escapes the argument.

With each calibration mean within 10⁻⁷ of the receipt, interval arithmetic
puts the two sign predictions below .117 and above .126 respectively.
Each third-period nominal rate is within .0005 of the stated eight-digit
values .43737160 and .06653618. Both weights stay positive with sum below
9. If each true rate discrepancy including calibration is at most ε, then
‖(S−I)e‖ ≤ √(18ε). Telescoping the unitary products bounds any terminal
event probability change at period n≥1 by (n−1)√(18ε). These are required
resolutions. The receipt reports model probabilities, without sampling.

## One more bin tests the other line

Prepare a fresh sharp AC copy with the same exterior. Exchange the C,D
labels of AD and transport the CD flux from +1 to −3, giving (BC,AB,CD)
= (0,−1,−3) in thirds. This supplied preparation costs no in-flight
observation. Assume the **same fixed S** for both launches. After two
writes the intermediate amplitudes before S are (γb,0). Thus P's
terminal CD bin (code 160) has probability

    τ = p |S₂₁|²,    p = |b|² = .499046265… > .499.

The lower bound holds throughout the calibration intervals above. A
zero forces S diagonal by unitarity. Together with Se = e it forces
S = I, giving the native transfer for every input on these six placements.
For a control, swapping AB and CD after every outer turn fixes e and
passes every AD test. It gives τ = p. At four writes the held AC and BD
rates on AC change from (.234801,.176198) to (.006639,.569544).

If τ is only an upper limit, both off-diagonal magnitudes are at most
δ = √(τ/.499). Each row sum of S−I has magnitude at most √2 ‖(S−I)e‖
≤ 6√ε. Its diagonal entries therefore have magnitude at most 6√ε+δ,
and the off-diagonal part has operator norm at most δ. Hence

    ‖S−I‖ ≤ 6√ε + 2δ.

For any input here the period-n terminal event error is at most
min(1, n(6√ε+2δ)) by telescoping. The bound compares S with identity at
the same true contact parameters. It omits preparation errors, and
zero counts in a finite sample require an upper confidence limit.

**2b · Scope.** The local clocks and transfer of the same link price to the
connected release are supplied. The frequency dependence comes from
eliminating a pair of placements at fixed microscopic coupling. Identifying
a physical momentum transfer, a rest threshold or intrinsic running of a
coupling requires an additional independent comparison.
