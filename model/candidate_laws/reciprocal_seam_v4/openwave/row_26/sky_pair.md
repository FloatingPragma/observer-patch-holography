# Can a local receiver see a signed change of Maxwell stress?

**Yes, in the prepared effective field.** A single temporal window at the centre detects a change with zero first-order change in the total energy. Reversing the second of two parallel packets keeps the electric reading and reverses the magnetic contribution. Their first-order contributions then cancel at the centre. A quadratic response can remain.

[Predicted probabilities](sky_pair.json) · [Calculation](sky_pair.py) · [Angular, temporal and oscillator checks](test_sky_pair.py)

## 2a · The apparatus and what is supplied

Take the effective free Maxwell comparison of the observer construction, “Maxwell comparisons on common domains” (`thm:sky-maxwell`). This calculation starts at its limit. It requires two independent calibrated current channels per bearing, a common angular convention and delay scale, positive solid-angle quadrature refining to the whole sky, vacuum ordered covariances and delivery of the matched records used by each receiver. Use flat reference coordinates with c=ℏ=1. Receiver C uses its calibrated time T from a marked event at X=0. Receiver D can repeat the inference after transforming its frame if D has access to the transformed bearing and delay strip. An independent copy predicts agreement of probabilities. No global clock is used.

Supply a coherent preparation of two field packets and the bounded phase measurement below. The vacuum comparison alone does not prepare the packets. Neither a sphere archive nor the seven-holder colour guide supplies this experiment. All numbers are calculated, in the frequency units of the chosen filters.

On each fresh trial take one component F of the electric or magnetic field. At C use the compact temporal average

    Q = ∫ fε(T) F(T,0) dT,        fε(T) = 15[1−(T/ε)²]₊²/(16ε).

Record the real phase hit with probability P=(1+Re⟨exp(iλQ)⟩)/2, including both answers. This is a bounded effect, measurable with a supplied coherent phase pointer. The test uses signed amplitudes from every bearing in the time strip |T|≤ε. It does not require a detector covering the global wave packets. If the physical algebra is specified by smooth spacetime tests in |T|+|X|<R, take ε<R and approximate this temporal test by smooth ones there. The finite variance below ensures convergence in the vacuum one-particle norm by smoothing in time and space. The same convergence holds for the finite-particle comparisons here. Actual delivery, bandwidth and approximating errors need independent checks.

## A two-sided preparation

Use the two disjoint frequency bands [1,2] and [2,3], ignoring their common endpoint. For each axis d select directions n with n·d≥3/4, solid angle Ω=π/2. Write x,y,z for orthonormal spatial axes. In the one-particle norm dk dΩ use the real wave function

    √k / √(Ω ∫band k dk)

on the indicated band and cone, zero elsewhere. Use transverse electric polarization

    e(n) = y − (n·y)(n+d)/(1+n·d),         b(n)=n×e(n).

Here d is perpendicular to y. These are unit vectors. The angular average at fixed n·d=c is (1+c)/2 times y or d×y respectively, by averaging over azimuth. Averaging c from 3/4 to 1 gives 15/16. Take dₐ=z and dᵦ=x. Also test dᵦ=z or −z. The two modes remain orthogonal in every case.

Choose phases for positive real electric amplitudes at C. Prepare

    |ψ(t)⟩ = (|0⟩ + t |1ₐ 1ᵦ⟩) / √(1+t²),        t = 0 or ±1/8.

The packet operators refer to the selected sky modes. A fair phase erasure keeps their occupation probabilities while deleting the vacuum-pair interference. The total normal-ordered Hamiltonian has mean t²/(1+t²) times the sum of the packet mean frequencies. Its derivative at zero vanishes.

## From hits to local stress

In these units the vacuum covariance of a component has positive-frequency weight k³ dk dΩ/(16π³) times its transverse polarization sum. This follows from d³p/[(2π)³2k] and one power of k in each field. Thus a vacuum-to-packet amplitude uses k^(3/2)/(4π^(3/2)). At the marked event the electric and magnetic vectors of packet j are Aⱼ y and Aⱼ(dⱼ×y), with

    Aⱼ = (15/16) ∫lo^hi k² dk / [4π √(hi²−lo²)],
    Aₐ = 35/(64π√3),         Aᵦ = 95/(64π√5).

The first variation of ½:(E²+B²): is twice the real part of the **unconjugated** dot products of the two electric and two magnetic vectors. The crossed result is

    τ = δT₀₀(0) = 2 Aₐ Aᵦ = 3325/(2048π²√15) ≈ .042473331.

It doubles for parallel axes and vanishes for opposite axes. For the crossed preparation at |T|+|X|≤R the departure from τ is at most τ·25 R²/(15/16)². Indeed the two plane-wave phases add to at most 5R in absolute value. Use 1−cos u≤u²/2 and bound the sum of polarization dot products by two before averaging. In particular the derivative stays positive in a small neighbourhood. The waves need not be compact in space and the cancellation at the centre for opposite axes need not hold away from it.

For the measurement replace k² in each amplitude integral by k² W(kε). The temporal multiplier is W(v)=15 j₂(v)/v² with W(0)=1, obtained by integrating the quartic window, where j₂ is a spherical Bessel function. The component variance is

    σ² = ∫₀^∞ k³ W(kε)² dk/(6π²) = 25/(8π² ε⁴).

The angular integral of the transverse projector is 8π/3 per component. For the radial integral use (jₗ²+jₗ₊₁²)′ = [2l jₗ²−2(l+2)jₗ₊₁²]/v for l=0 then 1. This gives ∫ j₂² dv/v=1/12. Choose λ=√2/σ, maximizing λ² exp(−λ²σ²/2).

Let gₐ,gᵦ be the two real smeared amplitudes in the tested component. Normal ordering exp(iλQ) gives the vacuum factor exp(−1). The diagonal pair multiplies this by (1−λ²gₐ²)(1−λ²gᵦ²). Each vacuum-pair cross term multiplies it by −λ²gₐgᵦ. Both diagonal terms cancel exactly on subtracting the two dial settings. For t=1/8,

    exp(1) (1+t²) [P(−t)−P(+t)]/(t λ²) = 2gₐgᵦ.

This equals the derivative of ½:Q²: at zero. Sum over six components on separate copies. In the specified orientations only E_y and B along −x can contribute. For the crossed pair only E_y contributes. Erasing the phase gives zero difference for every component.

| ε | E_y hit difference | Crossed slope from the hits | Relative window error bound |
|---|---:|---:|---:|
| 1/4 | .0000455122 | .04073855 | .05804 |
| 1/8 | .0000029349 | .04203356 | .01451 |
| 1/16 | .0000001849 | .04236301 | .00363 |

The square of a smeared field differs from the local stress. Since ∫T² fε dT=ε²/7, one has 0≤1−W(kε)≤k²ε²/14. On these bands the fractional loss of the crossed slope is at most 13ε²/14 for the tested widths. This controls point splitting for this tangent only. The magnetic reading in the parallel and opposite cases has the same finite-window magnitude as the electric one. At ε=1/8 an absolute error below 3×10⁻⁷ per hit leaves the crossed and cancelled two-component intervals disjoint with exact settings. This is a required accuracy, with no finite-shot claim.

## 2b · Which premise could this test?

The measurement gives a signed change of the free Maxwell stress in one frame. Applying a conformal vacuum ball first law additionally requires the actual regional algebra, its reference, the geometrically normalized generator and a valid entropy derivative with the chosen boundary convention. The hit entropy alone has no such identification. A finite regulator needs its own remainder control. To infer curvature the same region needs an independently established proper geometry, area calibration and fixed-volume stationarity. This travelling variation supplies no static mass, inverse-square acceleration or claim about the gravitational effect of the seven-holder colour preparations.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.sky_pair"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sky_pair"
~~~
