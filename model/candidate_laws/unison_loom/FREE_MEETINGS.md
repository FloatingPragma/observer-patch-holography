# Can extra turns survive straight travel between meetings?

**Yes. Even with free motion on every leg, a common fast
clock can reproduce every calibrated Loom sign probability
if the unmeasured meeting positions can move arbitrarily
little.** On the exact coordinates printed for the two
steady placements the match can be arbitrarily close.
Two repeated trips preclude exact equality there.
The distinction matters for finite observations.

[Calculation](free_meetings.py) · [Independent checks](test_free_meetings.py)
· [Placements](TRAVEL_CLOCK.md) · [Unrestricted paths](ROUTE_CLOCK.md)
· [Optical limits on clock rate](OPTICAL_BUDGET.md)

## 1 · What is fixed in the comparison?

Keep the four [level 2 deliveries](manifest.json), L2-6093,
7093, 8093 and 9093, under the manifest
[checked here](OPTICAL_BUDGET.md#1--what-is-available-to-the-two-observers).
Homes 0 and 319 compare the active records. Every final
[seal sign](SEAL_RATES.md) stays local. Use the same
transactions, contrasts, link and analyser rules throughout.
Home, meeting and loop coordinates are proposed descriptions.
The two receivers never read these numbers directly.

In each steady placement use a unit period, with U equal
to one million integer units. There are 320 homes, 480
meetings shared by two homes and 162 loop sites. Each
home list goes through three meetings and back to the
home in the next period. An exchanged hand switches lists
at a meeting. It always traverses exactly one departure
from a home per write. Assume the hand moves freely between
appointments, can change direction at them and keeps a
common frequency per unit proper time. During final delivery
it rests at home for an integer number of periods.
No force or energy accounting for turns is inferred here.

## 2b · Exact positions and exact probabilities

Two hand trips on L2-9093 repeat in the first two
writes. In each, the departure meeting is the last one
on the receiving list. The first measurement resets the
source before the second trip. Hold the geometry steady.

| Trip | Meeting | Leg indices | Absolute determinant |
| --- | ---: | --- | ---: |
| 102 to 103 | 737 | 102 and 1063 | 0.08936 |
| 107 to 106 | 634 | 107 and 1066 | 0.14085 |

For plus probability \(b+\Re(c e^{-i\phi})\) the determinant
of the two sine and cosine coefficients has magnitude
\(|\Im(\overline c_1 c_2)|\). Use the two opening contrasts,
the prepared link and its first update. The reader encloses
both determinants above 0.08 at 224-bit precision. A separate
replay checks both resets and the two settings. Equality of
the two probabilities on a trip fixes its phase modulo one
turn. Each trip must therefore take an integer plus \(1/12\)
turns. With one frequency the ratio of durations is rational.

But the two free durations are
\((\sqrt a+\sqrt b)/U\) and \((\sqrt c+\sqrt d)/U\)
with integer squared intervals. On each placement \(ab\),
\(cd\) and \(abcd\) are nonsquares by integer square root.
A rational ratio r would make
\(\sqrt{ab}-r^2\sqrt{cd}\) rational by squaring the duration
equation. Squaring again would make \(\sqrt{abcd}\) rational.
This rules out equality at any frequency under the given
coordinates. The four measured signs are single draws.

## 2b · Why finite precision changes that answer

Put each leg duration in the form \(a\sqrt d/U\) with d
squarefree and a a positive integer. The 10,240 legs
over both charts and all four histories give 10,237 distinct
d, all greater than one. The only three repeated classes
contain no departure from a home. Assign target phase in
turns \(t_e=1/12\) on departures and zero elsewhere.
The repeated classes therefore have compatible targets.

Write \(x_d=\sqrt d/U\). Together with one these numbers
are rationally independent. To see this, adjoin the square
roots of the finitely many distinct primes in the d one
at a time. At each stage the products of distinct roots form
a basis with independent sign flips. If the next prime had
a square root in the current field, each flip would send it
to itself or its negative. The basis products have distinct
flip patterns, so that root would be a rational multiple of
one product. Prime factorization rules this out. The extension
thus doubles the basis and preserves the flips, starting from
the rationals.

Choose frequency \(m+1/12\) turns per period, m integral.
For a singleton class target \(m x_d\) modulo one at
\(t_e/a-x_d/12\). For a repeated class use \(-x_d/12\).
Arbitrarily large m approach all targets simultaneously.
Indeed for targets y the mean over positive integers m of
\[
  \prod_d\cos^{2n}(\pi(m x_d-y_d))
\]
tends to the constant Fourier coefficient. Every other
term averages to zero by the geometric sum and independence.
With D classes this coefficient is at least
\((2n+1)^{-D}\) by the central binomial coefficient.
If every sufficiently large m missed some target by at
least \(\epsilon\) modulo one, with \(0<\epsilon<1/2\),
the mean would be at most \(\cos^{2n}(\pi\epsilon)\).
For large n that contradicts the lower bound. Thus even
with fixed positions the finite set of accumulated phases
and sign probabilities can approach the native values
arbitrarily closely. This gives no practical rate estimate.

## 2b · Exact agreement with small changes to shared positions

Keep every appointment time, home and loop position fixed.
Allow real displacements x of the meeting positions, the
same in every period. For each of 1,280 directed legs let
\[
 F_e(x)=\Delta t_e^2-\|p_j-p_i+x_j-x_i\|^2
\]
in integer chart units squared, with zero displacements
at homes. The derivative A at zero has 1,440 columns.
A floating QR decomposition proposes a right inverse B
rounded to multiples of \(2^{-40}\). Integer checks give
the maximum absolute row sums below on all eight placements.

| Quantity | Observed upper bound | Used in proof |
| --- | ---: | ---: |
| \(\|B\|_\infty\) | 0.136 | 1/7 |
| \(\|I-AB\|_\infty\) | 0.00031 | 1/256 |

An independent rank check uses the four incident directions
at each meeting. All four triple determinants are nonzero.
A left null vector must therefore have coefficients at that
meeting proportional to the alternating minors. A shared
leg must have the same coefficient from each end. Propagating
the scale ratios as fractions connects all 480 meetings
and produces an inconsistent cycle on every placement.
The only possible null vector is zero.

Write \(F(x)=F(0)+Ax+Q(x)\). With \(x=By\) and
\(\|y\|_\infty\le r=1/32\), the quadratic part has norm
at most \(12(r/7)^2\) and Lipschitz constant at most
\(24r/49\) in y. Each endpoint difference has three
components of magnitude at most \(2r/7\). For any
\(\|h\|_\infty\le1/64\) the map
\[
 y\longmapsto h+(I-AB)y-Q(By)
\]
maps the closed cube into itself and contracts by less
than 0.02. Iteration converges to a fixed point with
\(F(By)=F(0)+h\). Every coordinate moves by at most
\(1/(224U)\) periods in light travel units. The integer
checks leave over 200 raw units of slack on the cone
and speed limits, including links incident on loop sites.

Now take any integer \(m\ge10^{14}\). For each unshifted
proper duration \(s=\sqrt{F_e(0)}/U\) choose
\(s'=(k+t_e)/(m+1/12)\) nearest s with integral k.
The durations are positive by the checked slack. Since
\(s\le1\) and \(|s'-s|\le1/(2m)\),
\[
 U^2|s'^2-s^2|\le U^2(1/m+1/(4m^2))<1/64 .
\]
Thus one displacement per shared meeting realizes all
targets exactly. Shrinking r and taking larger m makes
the displacements arbitrarily small. The bound on m is
sufficient. It gives no minimum.

The phase commutes with the two transport blocks.
Every active write accumulates \(1/12\) turn modulo one
and the integer waits for final delivery also agree.
This preserves the conditional sign probabilities, including
after swaps and resets, with no change to the executable
or to the electric predictions. It leaves the same first
sign test under the [direct optical hypothesis](OPTICAL_BUDGET.md),
where the extra frequency is constrained from outside the
sign comparisons. An independent rate bound or a timed
comparison inside an interval would test this freedom.

~~~sh
python -B -m model.candidate_laws.unison_loom.free_meetings
~~~
