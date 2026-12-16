# An electric pilot through a live charge contact

**With the pilot off, moving and held charges give identical first moments on this preparation. Two correlations at the first stop predict how a pilot will change the reading at observer 20 at the second.** A combination of two ports which cancels the parked pilot responds by −.00013570 at half a unit of drive. Reversing the opening phase reverses the effect.

This is a numerical follow-up on the Level 1 chart with the **proposed [joint split action](../joint_field/ACTION.md)**. The initial tree rule alone does not run this experiment. It measures a change in signal transfer through one live scatterer. The subsequent free field propagation is identical on both arms.

[Computed expectations](live_pilot.json) · [Calculation](live_pilot.py) · [Checks](test_live_pilot.py) · [One-contact calibration](../joint_field/FIRST.md)

## 2a · Source, held control and prediction

Use release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Retain the 105 seams, c5 fluctuations, charges, exterior and matched records of the [first comparison](../joint_field/FIRST.md). At opening take its strict coherent difference of the two words on s=10→11, each with its own electric account. The lower is at 10 in the first, 11 in the second. The second electric entry is higher by J=3. Use zero magnetic means and add a coherent face-0 circulation of −3/2+u, oriented for a positive unit change on s. This continuous field setting preserves every divergence. The offset balances the two possibilities. The additional u is the pilot.

Exchange on s for one comparison then park, or park from the start. Both arms retain both field shears throughout. On fresh copies with **u=0**, at the first stop record the lower indicator at 11, E₀→₃, and the centred electric Z at 20→78. All three terminal questions commute. Take live minus parked differences of the two covariances with Z. Keep all trials. On other copies test u=±1/2 and read at the **second** stop

    Y = E₆→₂₀ − (22/465) E₂₀→₇₈.

Observer 20 uses the opposite of the outward reading for the first term. Its relative port gain is fixed by the parked comparison. No measured value from the driven release sets this gain.

| Reading | Unpiloted covariance difference with Z | Predicted derivative in u | Direct change at u=1/2 |
|---|---:|---:|---:|
| Lower at 11, first | +.010791745 | +.017608912 | +.008803866 |
| 0→3, first | −.000270934 | −.000442084 | −.000221033 |
| Y, second | held out | −.000271419 | −.000135704 |

All entries refer to changes from the matched parked arm. **Using the plus combination reverses every sign.** Removing coherence gives zero, as does adding the pilot only after the exchange closes. These controls concern the difference between arms. The parked pilot is observable on the individual ports. Taking odd contrasts across ±1/2, errors below .00003 per port mean separate the live difference from zero even allowing that error on both controls and the signal, with exact gains. The calculation gives expectations, not achieved precision.

## Why a terminal correlation predicts a pilot

Use K from the [independent electric impulse bank](../../research/observer_clock/ACTION.md). In translated coordinates let F be the incident field on s in the first word, so x=F+3/2 has mean u. Let P be the initial second-word projector, N the final projector pulled back, and T the integral of the pulled-back projector during the exposure. Both N and T are matrices depending on F. No intermediate measurement enters. The [electric derivative](../joint_field/FIRST.md#derivation-from-the-earlier-calibration) gives

    Δ lower = N−P,      Δ electric after one = J[eₛ(N−P)−K eₛ(T−P)].

For i=20→78 and h=6→20 one has Kᵢₛ=Kₕₛ=0 exactly. Neither port sees a live change at one. Moreover the free output at i commutes with F since the magnetic term in its input bracket is proportional to Kᵢₛ. Thus Z is the same field-only variable on both arms. At u=0 the pair (x,Z) is a commuting centred Gaussian, independent of the translated input word, with

    Var x=5.27910048,     v=Var Z=6.10062546,     d=Cov(Z,x)=.61285700.

In the stationary c5 reference, the one-step symmetrized covariance is (I−K/2)Σ for electric covariance Σ, since each mode has cosine 1−k/2 at eigenvalue k. The tests check d independently from face modes. It could also be calibrated on parked sharp copies by measuring the two commuting fields. No initial word or field reading is made on the coherent arm.

For either first reading O above, its live-minus-parked operator depends only on x and the word. Exponential tilting of the Gaussian shifts x by u, giving **exactly**

    Δ⟨O⟩(u) = Δ⟨O exp(uZ/d−u²v/(2d²))⟩(0),
    ∂ᵤ Δ⟨O⟩(0) = ΔCov(O,Z)/d.

The subtraction on the right uses terminal products within each arm. Neither the charge history nor an inferred value of T on any trial is needed. The finite exponential score has second moment exp(u²v/d²), so large drives are costly. The [calculation](live_pilot.py) integrates the conditional terminal differences using the two Gaussian coordinates and separately checks the driven means with the matrix exponential and its derivative.

## The held transfer and its sign

For either port h,i the second live change is J(K²)ᵢₛ⟨T−P⟩. Indeed two successive free updates after inserting the integrated transfer during the first electric shear give J[(2I−K)eₛ(N−P)+(K²−2K)eₛ(T−P)]. The measured bank and a [rational replay](test_live_pilot.py) give

    K₀→₃,ₛ = 2/87,      (K²)ₕₛ = (K²)ᵢₛ = −2/135.

The parked response of these two ports to face 0 is (0,0) initially and at one, then (−1/810,−31/1188) per unit drive. The Y combination cancels it exactly. The additional two-port vector has equal components, so a scalar gain on the parked signal cannot produce it. This predicts Y from the first reading at 0→3, including the sign.

For strict opening put g=π/4, β=J/108, w²=g²+β²x². At fixed x the two word shifts are

    ⟨N−P⟩ = gβx sinc²(w),    ⟨T−P⟩ = gβx ∫₀¹ l² sinc²(lw) dl,

with sinc(z)=sin(z)/z. Both are odd. At zero pilot every electric mean difference therefore vanishes, also after any common free continuation. With variance V=Var x the residence derivative is its Gaussian mean weighted by x/V. Using sinc²(z)≥1−z²/3 gives the lower bound

    gβ[1/3−(g²+3β²V)/15].

At positive u multiply this derivative bound by u exp(−u²/(2V)) for a bound on the finite change, by pairing ±x and using sinh(y)≥y for y≥0. Thus the strict Y slope is below −.000268 and its half-unit change below −.000130 without relying on numerical cancellation.

**2b · Scope.** The pilot changes the electric price and the resulting source during the visit. Switching, field fluctuations, the joint action and calibrations are supplied. The free propagation kernel and detector settings stay fixed. Both ports first show a mean response to the pilot at the same second stop on either arm. This is a control for a source-dependent return. It gives no proper travel time, metric response or gravitational strength.
