# Does the first charge line determine when the response changes?

**Three delays fix the complete delayed response of this guide. The first visible resonance depends on how the probe couples.** The long wave changes even below the first resonance. The middle wave misses that resonance exactly. A phase control preserves every fixed-setting spectrum and every sharp position history but removes a resonance. One additional charge measurement distinguishes that control.

[Readings](spectral.json) · [Calculation](spectral.py) · [Independent periodic checks](test_spectral.py) · [Finite integer probes](induced.md) · [Balanced modes](README.md)

## What is measured and what is inferred?

Use the same four holders 2 → 5 → 7 → 4, the balanced lower and three colours, integer bypasses (1,0,−1), fixed exterior and fresh terminal copies as in the [first-line measurement](README.md). Two matched local counts make one sweep, middle contact then outer contacts. The receipt pins Level 1, seed 2026120113, release 20261203-electric-seams-v1 and both calibration files. The archive supplies the contacts. Later charge frequencies are simulated follow-ups.

The registered releases below use integer fields. To interpret a weak probe, **add a mathematical interpolation** of the same internal electric square by a real displacement α h, constant through each sweep. Allow α to change between sweeps in this diagnostic only. There is no such continuous external drive in the registered release. The comparison tests the internal phase, excluding bypass prices. It differs from averaging the outputs at two integer settings.

Take g = π/4 and χ = 1/108 from the [independent calibration](origin.md). In position order let v = (1,1,1,1)/2 and Sᵢⱼ equal +1 at or right of cut j and −1 to its left. After removing the constant balanced phase, F(α) is the two-visit sweep. Each visit adds

    α W + α² χ ‖h‖² I,      W = 4χ diag(S h).

Write F = F(0), with Fv = v. For the response conjugate to the probe use B(α) = i F(α)† F′(α). On a stationary mode its expectation gives the phase derivative by differentiating the eigenvalue equation. The direct sweep curvature is D = 4χ ‖h‖².

## From measured transitions to the complete response

The three excited phases are ω = (1,3,5) π/6. Recover their projectors Π from the [six existing phase launches](threshold.json). On each cut j the minus probability minus the plus probability at each holder at sweep n is the imaginary part of Fⁿ diag(Sⱼ) v. Multiply by i exp(iω n)/6 and sum over n = 0,…,11 to get Π diag(Sⱼ) v. The three cut vectors and v span all four positions. Frequencies alone lack this information.

Let P and R project onto the normalized middle difference and the two outer differences respectively. Put x = 2g, M = exp(−ixP), q = (1−exp(−ix))/(ix), A = I+(q−1)P and L = I+(q−1)R. For w = (I−vv†) Wv the insertion and the immediate term are

    b = (I−vv†) B(0)v = (A† + M† L†)w,
    c = ⟨v,B′(0)v⟩ − D
      = 2 Im(w† L A w) − 2(x−sin x) w†(P+R)w / x².

Indeed differentiating the sweep inserts W at each possible time within both unit visits. The integral of the unperturbed turn on a difference direction is q. Two insertions in time order give twice the imaginary part of the propagation between them, plus the direct square derivative. For insertions in different visits the two integrals give L A. Within one visit the imaginary integral is −∫₀¹(1−t) sin(xt) dt = −(x−sin x)/x². Charging throughout each visit is essential.

After a perturbation one sweep contributes the centered tangent −i F b. At delay n ≥ 1 the change in the inferred conjugate reading per unit perturbation is therefore

    Kₙ = 2 Im(b† Fⁿ b) = −2 Σᵣ ‖Πᵣ b‖² sin(n ωᵣ).

This delayed term is accessible entirely on the balanced release. Supply four preparations (v + z b/‖b‖)/√2, z = 1, −1, −i, i, with matching electric writes. The terminal probability differences for the first pair and second pair give the real and imaginary parts of Fⁿ b/‖b‖ at every holder. No sensor reads an intermediate trajectory. These launches require controlled phases.

At n = 4,5,6 the values are K₂,K₁,0. The next six have the opposite sign. The held delay eight returns −K₂, including +.01519544 on the long wave. For z inside the unit disk this gives

    Σₙ≥₁ Kₙ zⁿ = [K₁(z+z⁵) + K₂(z²+z⁴) + K₃ z³] / (1+z⁶).

Taking the radial limit to z = exp(iΩ) away from resonance gives the internal response divided by the direct curvature,

    G(Ω) = 1 + [c − Σᵣ ‖Πᵣ b‖² sin ωᵣ / (cos Ω − cos ωᵣ)] / D.

A line with zero weight has no pole. At zero frequency G is the lowest phase curvature divided by D. For a periodic perturbation αₙ = τ cos(Ω n) of period m with Fᵐ nondegenerate on v, the phase curvature of the m-sweep product divided by D Σ cos²(Ω n) gives the same result. Differentiate the product phase once to sum the conjugate readings weighted by the cosine. Its periodic tangent on each excited mode solves yₙ₊₁ = exp(−iωᵣ)(yₙ − i cos(Ω n) Πᵣ b). The radial sum gives this unique periodic solution. A second derivative and the cosine average give the displayed response. The test independently multiplies all visits with periods 1, 26, 6 and 3 and checks the curvatures by symmetric differences.

| Link profile | G(0) | G(π/13) | G(π/3) | G(2π/3) |
|---|---:|---:|---:|---:|
| Long, π/4 | .072486 | −.173729 | 1.286692 | 1.047175 |
| Middle, π/2 | .910746 | .909037 | .853638 | 1.082069 |
| Short, 3π/4 | .967785 | .967687 | .965552 | .942705 |
| Outer (1,0,1) | .520136 | .396979 | 1.126122 | .994940 |

Use the [neutral spatial ruler](../probe_scale/README.md). The middle perturbation preserves reflection and couples v only to π/2. The first line has weight .00882203 on the long wave and about 4.95 × 10⁻⁸ on the short one. A small nonzero weight can evade detection. With exact b, c and clock, absolute probability errors ε in the four launches give a K error at most 8√2 ‖b‖² ε by the four-component norm bound. The five numerator terms then give G error below 10ε throughout the table. This bound excludes calibration error. A negative ratio denotes reversed response in the interpolation.

## Fixed spectra can miss a changed resonance

For the outer probe compare the supplied control F̃(α) = V(α)† F(α) V(α), with V(α) = exp(−iα H) diagonal. Every fixed-setting spectrum is identical. In every fixed-setting sharp position history the end phases cancel from probabilities and the intermediate phases commute with position readings. Yet b changes by (I−F†)Hv. The static curvature stays fixed while the delayed weights can change.

Choose H diagonal with entries (a,d,−d,−a). The first odd mode in the outer and inner odd basis has component ratio (√3−1)(1+i)/2 from the [odd sweep](README.md#why-this-is-the-first-line-on-the-guide). Its real and imaginary parts thus allow the two real settings to cancel the first projection exactly. The solution gives a ≈ .323605 and d ≈ −.782919. The middle projection vanishes by parity. Only 5π/6 remains. At π/3 the diagnostic ratio becomes −1.071106.

A **fixed integer** outer input with uniform coherent launch tests the phase convention. Holder 5 reports the negative lower at the first sweep with probability .219768 under v4 and .446122 under the control. Error below .11 per probability suffices. This distinguishes a real boundary operation relative to a fixed preparation. Changing the launch phases together with the basis would remove that distinction.

The first resonance therefore requires an identified transition **and** a measured coupling to it. There is smooth dispersion before that pole. This is the spectrum of a prepared medium. It establishes neither the lightest physical charged excitation for [OW-23](../row_23/README.md) nor a rest-energy anchor for [OW-15](../row_15/README.md). A constant price per stock independent of the probe drops out of all the derivatives and relative phases here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.spectral"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_spectral"
~~~
