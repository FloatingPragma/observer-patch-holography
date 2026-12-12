# Can one observer measure the vacuum rate if the beacon moves sideways?

**Four echo durations can identify a candidate rate without measuring any direction or knowing the beacon's clock.** This works in the increasing-range experiment below. A fifth duration checks the prediction. On the [seven archived exchanges](../comoving_echo/README.md) a different consequence applies because the radar intervals are almost constant and the midpoints are uneven. At Level 202 the [direct angular test](angular/README.md) on the double-duty hand excludes rates of 0.007115 per reference radian and above on the free, direct-light interpretation at 99% simultaneous coverage. The wider original intervals below exclude rates from 0.008539. The same readings allow zero. This strengthens the [radial result](../free_radar/README.md) and allows arbitrary transverse motion. No survey of a material shell, synchronous clock or early cosmic epoch enters the test.

[Design](DESIGN.md) · [Finite identities](Echo.lean) · [Reduction](read.py) · [Results](receipt.json) · [Tests](test_read.py)

## What the receiver needs

Observer 0 sends a tag at home time s. The same freely moving beacon reflects it immediately. Observer 0 receives it at r. Set m = (r+s)/2 and x = (r−s)/2. Both are in the same proper clock units. Require a geodesic home observer, a geodesic beacon and direct null travel throughout one region of constant nonnegative spacetime curvature. The positive branch uses h = c√(Λ/3). The vacuum identification and conversion of hand phase to elapsed proper time are independent physical premises.

Use the [usual hyperboloid representation](https://arxiv.org/abs/astro-ph/0307311) of a positive constant-curvature patch in units of its radius. The following derivation only uses the light and geodesic comparisons. The ambient coordinates are eliminated. The home geodesic at t has coordinates (sinh ht, 0, cosh ht), with the middle slot a three-vector and the first axis negative. The dot product of the reflection with each home endpoint is one, since both endpoints have norm squared one and their difference from the reflection is null. Boost to the frame at m. For reflection components (Q, X, P) the two constraints give

    P cosh(hx) ± Q sinh(hx) = 1.
    Q = 0,   P = 1/cosh(hx),   |X| = tanh(hx).

Here x > 0. Returning to the home frame gives time and last components sinh(hm)/cosh(hx) and cosh(hm)/cosh(hx). A timelike unit-speed geodesic lies in a fixed linear two-plane. Indeed its ambient acceleration is normal to the hyperboloid, and differentiating its norm twice gives Y″ = Y in radius units. Two distinct midpoints give independent projections onto the time and last axes. Hence every spatial component is a fixed linear combination of those two projections. The unobserved direction disappears on taking the norm of

    W(m) = cosh(hx) X = A cosh(hm) + B sinh(hm),
    |W(m)| = sinh(hx).

A and B need not be parallel. [Lean](Echo.lean) checks the two light constraints, the linear projection and the finite recurrences. The geometric inputs and the analytic inequalities below are given here. At h = 0 the corresponding vector is the ordinary inertial position in light-time units, affine in m, with length x.

## Four equally spaced midpoints, with a fifth reserved

For four increasing x values at equally spaced midpoints with gap d, set Uᵢ = sinh²(h xᵢ), Dᵢ = Uᵢ₊₁−Uᵢ. Squaring W gives a linear combination of exp(2hm), exp(−2hm) and a constant. On the flat branch use Uᵢ = xᵢ², a quadratic in m. Both branches require

    F(h) = (D₂ + D₀) / [2 cosh(2hd) D₁] = 1,
    U₄ = U₃ + 2 cosh(2hd) D₂ − D₁.

This holds for actual radar midpoints. Equal launch intervals alone would not suffice. One can check the gaps on receipt.

**Uniqueness on a stated domain.** If 0 < x₀ < x₁ < x₂ < x₃ ≤ d/2, F decreases strictly from its flat limit to zero. Each Dᵢ is the product of sinh at h times the sum and difference of the adjacent x values. For t > 0,

    0 < t coth t − 1 < min(t, t²/3).

The linear bound follows from exp(2t) > 1+2t. For the quadratic bound differentiate (3+t²)sinh t − 3t cosh t to obtain t(t cosh t − sinh t) > 0. Thus each logarithmic derivative of Dᵢ exceeds 2/h by less than both 2x₃ and 4h x₃²/3. The same bounds hold for their positive sum. The logarithmic derivative of cosh(2hd) is 2d tanh(2hd). This exceeds d when 2hd ≥ 1, and is at least 2hd² for 2hd ≤ 1 by concavity of tanh on [0,1]. It dominates the difference in logarithmic derivatives. The exponential growth of the denominator gives the zero limit. Consequently F(0) > 1 gives a single positive candidate, equality selects zero and a smaller value fails. A physical interpretation also requires the geodesic premises. The test supplies a necessary condition, with no guarantee of a trajectory for arbitrary noisy data.

**Controls.** Take orthogonal A and B of length 1/32, d = 1 and h = log 2. This really gives a timelike two-plane, spanned by (0,A,1) and (1,B,0). The measured half-times in this synthetic geometry are 0.045077, 0.065698, 0.127600 and 0.253756. They recover log 2 and predict **0.500004** at the next midpoint. Adding 0.01 to the last half-time fails. A stationary direction, even allowing reversals at the correct rate, misses the first three. A flat path with squared speed 0.004841 and position-velocity product −0.001278 matches those three and predicts **0.194752** for the fourth. An independent transverse flat path with speed and impact parameter both 1/16 gives increasing durations, rate zero and the correct fifth. These controls test the inverse. They supply no source for Λ.

## Seven actual tags on the registered apertures

Use release `20261203-electric-seams-v1`. The [full addresses, manifest hashes and launch records](receipt.json) identify the slot-zero pairs, observer 0 and owner 268435456 on Level 13, observer 0 and the beacon at offset 1597151106 on Level 202, radius 3,000. The latter centre is offset 1597151118. The two home origins are local. The enrolled routes and initial reports are archived. The matched-replica hand readings and passive tags were commissioned. Each pair reports seven challenges, at local launch labels 9, 18, 27, 35, 44, 53 and 61. Only the home quadrature counts date the round trips in this reduction.

Use all 35 ordered-in-time triples of echoes per panel. As in the original counter, the instrument must keep each phase advance in (0, π) without missed windings. The inherited simultaneous 99% Hoeffding coverage of 780 simulated frequencies yields a phase error below 0.008273 radian, divided by the pulse duty on conversion to reference radians. The pad above 0.008271854 covers phase evaluation and decimal rounding. The reported ratio upper endpoints apply at the favourable corners of those widened, floating-centred boxes. Coverage includes all triple choices together under the original model. It covers neither the supplied conversion to physical units nor a misidentified reflection. For any three midpoints with gaps a and b, the vector interpolation identity and the triangle inequality require

    sinh(h x₂) sinh(h(a+b)) ≤ sinh(h x₁) sinh(hb) + sinh(h x₃) sinh(ha).

**Endpoint uncertainty.** To favour this inequality widen the outer two launch-return windows and narrow the middle window. This accounts for the fact that one stamp sets both the midpoint and the range. To see why it is conservative, let P(t) solve P″ = h²P between the outer endpoints with values y = sinh(h x₁), z = sinh(h x₃). Its interpolated middle value is the right side divided by sinh(h(a+b)). At the left endpoint P′/h = (z−yC)/S where C and S are cosh and sinh of h(a+b). Disjoint echo windows imply a+b > |x₃−x₁|. Thus C+yz > √((1+y²)(1+z²)), giving (P′/h)²−P² < 1 by [the slope identity](Echo.lean). This expression is constant. The interpolated range asinh(P)/h therefore has speed below one. Increasing an endpoint range by at least its midpoint shift raises the interpolated curve on the common domain. Equivalently its differential is a positive interpolation weight times h cosh(hx) dx − P′ dm at that endpoint, with the weight multiplying the whole difference. Narrowing the middle window reduces its range by at least its midpoint shift.

**All rates beyond the bound.** Divide each term on the right by the left. In each ratio the two positive arguments of the denominator have both a larger maximum and a larger sum than those of the numerator, checked with outward rounding. The logarithmic derivative of sinh(ht) in h is t coth(ht), increasing and convex in t > 0. Its second derivative is 2h (ht coth(ht)−1)/sinh²(ht). Therefore the sum of the two derivatives is larger for the denominator. This follows directly by first increasing the larger argument, then transferring any necessary amount from the smaller to the larger. Both ratios decrease. The computation encloses the ratio at the first excluded grid rate and the preceding grid point. It need not sample any larger rate.

| Replay | Single pulse | Two pulses |
| --- | ---: | ---: |
| Level 13 | 0.011372 | 0.007981 |
| Level 202 | 0.011146 | 0.008539 |

Each entry excludes h at or above that value in inverse reference radians. In every panel the first, fourth and seventh give the tightest of these bounds. A common duration of 1.448 fits all seven on each panel, since the fourteen clock endpoints are distinct. A stationary flat witness survives. The [one-contact delay control](../free_radar/readings.json) also shows why a prompt return needs independent support.

## Is 0.008538 the expansion rate?

**No.** The [simultaneous angular bound](angular/README.md) excludes the example itself on the clock-count model. The threshold from echoes 1, 3 and 7 is 0.007115 per reference radian under free motion. A separate argument allowing dependence between the two counter banks excludes rates from 0.008258. If the reflector also follows the expansion, echoes 1 and 7 exclude rates from 0.000220195 with the direct angular bound. Zero passes. These are one-sided tests under specified geometry and calibration. Passing a necessary inequality alone does not exhibit a trajectory.

**Earlier, looser clock intervals.** A [constructed oblique trajectory](WITNESS.md) fits the seven Level 202 double-duty observations at 0.008538 per reference radian. The first excluded grid value is 0.008539. Those numbers locate the upper edge of compatibility under the stated assumptions. Zero fits the same clock boxes. No claim of a uniform likelihood over rates follows.

A freely moving reflector need not follow the comoving flow. Impose the stronger [comoving hypothesis](../comoving_echo/README.md) and compare the same seven hand readings on the same scale. The double-duty clock advances twice as many radians per appointment as the reference. A rate per raw double-duty radian must therefore be doubled to express it per reference radian. In those original intervals the compatible comoving interval is **0 to 0.000315446** after rounding outwards. Taking 0.008538 as the comoving vacuum rate would imply more than 37.87% scale growth during the experiment. The observed durations allow at most 1.195% on this interpretation. The deliberate oblique example is free to move relative to the expansion.

The [static screen formula](../static_cap/README.md) gives 55.26745 km/s/Mpc or 1.79110 × 10⁻¹⁸ s⁻¹ for the vacuum term with the stated calibration. Matching the oblique example to that rate by choice of units would assign about 151 million years to one reference radian. The new free-motion exclusion instead requires less than 125.88 million Julian years per reference radian for that prediction to fit. No independent clock reading fixes the conversion. For comparison the [one Planck time per pulse hypothesis](../../../clocks/UNITS.md) gives 0.723596 reference radian per pulse and only 1.33448 × 10⁻⁶¹ per radian for the predicted vacuum rate. The two hypotheses have vastly different implications. Only an independent calibration can connect the units.

Replaying booked hands more often cannot supply the free-motion and direct-light premises. These results leave the physical horizon identity open and impose no additional prerequisite on the static proof.

## Reproduce

From the research root, with mpmath and the project Lean environment, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.sky_radar
python3 -B -m "$m.read"
python3 -B -m "$m.witness" | diff - model/candidate_laws/reciprocal_seam/openwave/row_28/sky_radar/witnesses.json
python3 -B -m "$m.units"
python3 -B -m unittest "$m.test_read"
(cd Lean && lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/sky_radar/Echo.lean)
~~~

The [mounted replay](../free_radar/README.md#reproduce) checks the common enrolled records, hand counts and delay control before this reduction. The primary receipt SHA-256 is `657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6`.
