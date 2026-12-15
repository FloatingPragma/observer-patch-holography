# One clock average separates spatial change from attraction

**A rise in logical entropy and a nonnegative mean clock response suffice to predict some extra inward acceleration**, conditional on the physical balance below. The same spatial change alone permits exactly zero extra acceleration everywhere.

[Targets](rim_mean.json) · [Calculation](rim_mean.py) · [Independent checks](test_rim_mean.py) · [Measured entropy directions](two_units.md) · [Rim correction in Lean](RimShift.lean)

## 2a · Two tags and one sampled receiver

Use either end GHI or BFA of the [five-label comparison](two_units.md). The registered source gives the unresolved slope \(z=\delta Z=\pm\ln(2)/6000\) or \(\pm\ln(3)/6000\). Reverse the small reweighting of the pooled reference to reverse the slope. The logical slope is \(-z\). The following clock, ball and release comparisons are predictions for an independently identified region of that same drive.

Use a regular stationary spherical ball, common light, clock and free motion geometry, and a supplied unit de Sitter blank
\[
 ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2,\qquad
 N_0^2=F_0=q(r)^2=1-r^2 .
\]
Fix the **areal** radius \(R=1/2\) for timing. On each repeat draw a stationary interior observer at r by the blank cumulative probability \(r q(r)/(R q_R)\), where \(q_R=q(R)\). Its derivative is positive throughout. Match these same radii under the variation. The observer sends two tagged signals to Rim. Take the log of Rim's arrival spacing divided by the emission spacing and average its change over the lottery. Call this slope C. A stationary repeatable path gives
\[
 C=\mathbb E[n(R)-n(r)],\qquad n=\delta\log N .
\]
Local origins and stable clock gains cancel. Bound gain drift, delivery bias, profile coverage and derivative errors independently. A finite list of stations needs an interpolation bound.

## 2b · What this determines

Assume the register supplies the physical entropy derivative and that fixed-volume stationarity with an independently movable entropy-neutral rim holds at independently calibrated \(\eta>0\). The [spatial result](two_units.md) gives
\[
 m=-r\,\delta F/2,\qquad I=\int_0^R r m/q^3\,dr=-Rz/(8\pi\eta q_R).
\]
Use a separate fixed-r station survey for the clock reading. A body released at rest records initial areal acceleration \(-F\partial_r\log N\) in its own proper time. Its extra inward component is \(a=q^2 n'+2m/q^2\). Integration by parts gives
\[
 \int_0^R (r/q)a\,dr = \int_0^R r q n'\,dr+2I=R q_R C+2I .
\]
Hence the mean with normalized weight \(r/[q(1-q_R)]\) obeys
\[
 \boxed{\eta\bar a=3.2320508\ldots\left[\eta C-z/(3\pi)\right]} .
\]
The multiplier is \(R q_R/(1-q_R)\). Compare a lower bound on \(\eta C\) with an upper bound on the signed threshold. A positive gap forces an inward **change** somewhere inside. It need not overcome the blank expansion.

| Unresolved slope z | Threshold for ηC | η times mean inward change if C = 0 |
|---|---:|---:|
| ± ln(2)/6000 | ±.00001225753 | ∓.00003961697 |
| ± ln(3)/6000 | ±.00001942773 | ∓.00006279141 |

**Matched control.** Take \(m=c r^3 q^3\) with \(c=5I/R^5\) and \(F_t=q^2-2tm/r\). At fixed spatial data choose \(n'= -2k c r^3/q\). The inward change is \(2(1-k)m/q^2\). Thus k = 0 and 2 give opposite signs. For k = 1 even the finite choice \(\partial_r\log N_t=-r/F_t\) preserves the blank acceleration exactly. This is a local metric control without imposed field equations.

The [material returns](../row_27/return_fringe.md) do not calibrate C. Nor does a positive mean determine an exterior inverse square, an independently weighed energy or its coupling. The [two-band test](middle_clock.md) has different premises.
