# What can bearings tell us when the clocks and wave law drift?

**Five mean angles separate a first-order change of shape from four changes in the wave calibration.** A sixth mean tests the prediction. This comparison returns to the very same six holders as the entropy probe. No assumption of equal proper duration per local sweep is needed. A shared pitch standard and identified crossings are still necessary.

[Registered local readings and synthetic controls](bearing_drift.json) · [Calculation](bearing_drift.py) · [Interval and detector tests](test_bearing_drift.py) · [Fixed-dispersion calculation](speed_area.md) · [Finite volume bounds with another probe](timelike_volume.md)

## 2a · Local calibration

Use the [two-count source measurements](short_echo.md) on 288–291–290–481–483–480. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On fresh copies of the dephased, middle, inner and even inner comparisons at uniform reference use the [opposite signed injections](../row_27/dispersion_survey.md) and [current calibration](../row_27/cell_current.md). At count one compare the two spatial fringes in both quadratures. At three compare the central return on each input ray. From the paired trials obtain the envelope pitch k and frequency ω. The changes in hit probabilities from two to three give the current v. Include waits and every miss.

Use k=.1, .4, 1.25, 2.2, 2.9 and reserve 1.8 radians per cell. On all four source choices the local calibration agrees with

    cos ω = 1−d−p(1−cos k),     d=0,     p=1/2,      v=p sin k / sin ω.

The two sign choices subtract out the common preparation. This is evidence for the local coefficients. It cannot demonstrate that an intervening region refracts a signal.

## 2b · Independent angular test

Use the [same first exits](timelike_volume.md#2a--one-observers-record) and mean Jᵢ=∫₀¹3b²Φᵢ(b) db for each launch. Require calibrated angles, complete static spherical coverage, an isotropic wave and one regular turn for every nonradial ray. The conserved angular momentum is assumed to be r k sin α with the same proper length per pitch unit at all shells and a known zero of momentum. Here α measures direction from radial. The alternating carrier has already been removed. At each setting hold the rim pitch fixed while changing the source.

Let N be the relative lapse, τ the proper time per local sweep, and H the ratio N/τ divided by its rim value. Normalize the conserved frequency so that Hω(k;d,p)+U is constant along the ray. A common energy offset redshifted by H can be included in U. The local d,p and the frequency offset U may change across shells. The reference has constant rates and dispersion, uniform potential and flat geometry. All derivatives are at that reference. Use brackets for the reference volume mean 3∫₀¹ x²(·) dx at x=r/R.

Angular momentum conservation gives the turning coordinate w=r k(local)/(R kᵢ). The [positive angular integral](speed_area.md#2b--removing-the-clock-profile) then gives Jᵢ=4∫ w³dℓ/r. Write B=3V/(4πR³), h=δ log B, jᵢ=δ log Jᵢ. Differentiating that integral yields jᵢ=h+3⟨δk⟩/kᵢ. Differentiating the frequency relation gives

    jᵢ = h − 3 [ωᵢ n + z + (D + P(1−cos kᵢ))/sin ωᵢ] / (kᵢ vᵢ).

Here n=⟨δ log H⟩, z=⟨δU−δU(rim)⟩, D=⟨δd−δd(rim)⟩ and P=⟨δp−δp(rim)⟩. In particular, a frequency drift due to the clock cancels along with any physical lapse contribution to n. This experiment cannot measure the lapse separately. The gap coordinate is d=1−cos ω(0). At the gapless reference a positive first derivative of d describes a one-sided family.

On the first five settings, the weights on jᵢ to recover h are approximately

    −.013029, .362366, −2.468002, 3.908238, −.789573.

The test inverts the whole matrix and separately predicts the sixth reading. For the first four settings alone a change (h,n,z,D,P) ≈ (1,1.083511,−.010656,.000590,−.717370) times an arbitrarily small positive factor hides the shape change. It gives a fifth slope of about −1.26651 times that factor. This ambiguity concerns the four stated settings and allowed independent drift parameters.

**Error budget.** Give k,ω,v absolute uncertainties 10⁻⁷ each around the nominal local calibration. Let A be a possible five-row design and W the nominal inverse. Interval evaluation gives ‖AW−I‖∞<.002. The first row of W has absolute sum below 7.542. For the actual inverse the sum is below 7.542/.998. The sixth-row prediction has absolute gain below 1.142/.998. For example, if each measured j has error ≤ε, the nominal shape estimate has error at most 7.542 [ε+.002 (‖j_measured‖∞+ε)/.998]. This assumes exact applicability of the linearized equation. The error of a finite change, preparation, angle integration and the achievability of the stated local calibration precision require their own budgets.

## Controls and the gravity inference

Take radial stretch 1+t G x², log H=.02 t(1−x²), U=.003 t(1−x²), d=.0004 t(1−x²), p=.5−.002 t(1−x²). Hold the rim fixed. The synthetic calculation solves for each local pitch before integrating the angular moment. One-sided slopes from t=0,.0001,.0002 recover h within 2×10⁻⁸ of zero for G=0 and .06 for G=.1. In the second case the first and fifth measured slopes are both negative. Adding .01 t(1−x²) to the offset at the reserved pitch only leaves all five estimates unchanged and misses the sixth by .012628.

**Unresolved ruler.** If local momentum is c(x)k with c=1 at the rim, the inferred h becomes h+3⟨δ log c⟩. Changing r to r/c and dℓ to dℓ/c with the same local k preserves both the turning coordinate and every angular integral. It changes the volume. The [independent echo](../row_27/phase_range.md) would help under a separate clock calibration. A pitch offset also requires a new calibration. The held sixth setting alone does not establish the proper standard.

The [source prediction](six_radii.md#2b--what-gravity-would-predict) is h=3κDⱼ/j³ under first-order fixed-volume subtraction. These Dⱼ are entropy coefficients, unrelated to the drift parameter D. The geometry experiment infers h without their values. All angular paths here are synthetic. Matching one weighted shape does not establish the common stress, absolute coupling, light bearing or free acceleration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.bearing_drift"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_bearing_drift"
~~~
