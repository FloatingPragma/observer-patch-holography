# Do the outgoing pulses retain a phase from their encounter?

**Yes, in a finite comparison on the 44-holder path.** At count 60 two calibrated launch settings give different frequencies of coincident occupancy at **1557807079 and 1557807050**. For inward gradients ±π/4 they give .020990 and .017121. Reversing the phases of both the original launch and the gates leaves every original two-address probability unchanged but interchanges those two new replies. The separated signal can therefore distinguish alternatives tied on the entire earlier pattern of positions.

[Original collision](../consensus/HEADON.md) · [Computed comparisons](scatter.json) · [Calculation](scatter.py) · [Independent replay](test_scatter.py) · [Switch work](../consensus/FLIGHT.md)

## How the receivers compare phases

Keep the same upper labels, 44 holders, fixed exterior, zero electric readings, priorities and five continuing records per sweep. Each holder counts from release, waits included. Use separate preparations stopped once each. The two launches occupy sites 12–18 and 25–31, with zero-based path indices. Call their joint preparation v. Give each of the D = 946 possible pairs equal amplitude 1/√D in a second preparation u. Every exchange just permutes the alternatives of u, so the [registered half exchange](../../SPEC.md#the-local-comparison) fixes u. The coherent preparation and occupancy detectors are supplied.

On fresh copies launch u + z v for z = 1, −1, i, −i, dividing each by its own norm. The observers compare the two addresses reporting an upper. For any given pair multiply its frequency by the squared launch norm to obtain p(z). Expanding the four probabilities gives the complex reading at that pair relative to u,

    V = (√D / 4) [p(1) − p(−1) − i(p(i) − p(−i))].

The two frequencies above use i and −i with their original phase convention held fixed. Their squared launch norms are both 2. Without an independent sign convention reversing the detector too would preserve the replies. A common phase paid by every two-upper alternative drops out.

## The outgoing comparison

Propagate the two pulses separately under the same one-upper gate and form their antisymmetric product F, initially v in ordered coordinates. This is the [free control](../consensus/HEADON.md#a-control-with-identical-one-body-motion). Weight the joint readings by the conjugate of F at each pair. Give zero weight to gaps smaller than seven links, the minimum launch gap. Write Q for that mask. Form Z = ⟨F,QV⟩ on **all attempts**, without dividing by the probability of passing the gap test. The signal strength and phase are |Z| and arg Z. Both use the same zero at release. In particular, preserving all final position frequencies but assigning each amplitude the corresponding phase of F would give real nonnegative Z.

| Gradient magnitude | Launch | Probability of gap ≥ 7 | Re Z | Im Z | Phase in radians |
|---|---|---:|---:|---:|---:|
| π/4 | Inward | .833843 | −.485077 | .470122 | 2.371849 |
| π/4 | Outward | .988255 | .986572 | .000775 | .000786 |
| π/6 | Inward | .669314 | −.255155 | .218704 | 2.432967 |
| π/6 | Outward | .983810 | .981524 | −.000538 | −.000548 |

At count 10 all four separated phases are zero to numerical precision. The outward trial at count 60 includes end reflections. The two inward phases differ despite the same exchange rule. These are finite packet comparisons. A single asymptotic scattering angle, intrinsic running, a time delay or a spin assignment does not follow.

## Predicting the phase from earlier contacts

At count t let Bₜ propagate one matching under the free control. Let Pₜ select the pairs occupying both ends of one about-to-act contact. On this subspace Bₜ applies the one-upper determinant −i. The registered operation fixes these pairs. Elsewhere the two agree. Hence the registered step is Bₜ[I + (i−1)Pₜ].

Set W(T) = QF(T), then calculate backwards with Wₜ = Bₜ†Wₜ₊₁. This is a calculation of detector weights. It requires no physical reversal. Subtract consecutive values of ⟨Wₜ,Vₜ⟩ and sum to get

    Z(T) = ‖QF(T)‖² + (i−1) Σ_{t=0}^{T−1} ⟨Wₜ,Pₜ Vₜ⟩.

Only coincident replies at the active contacts on the earlier stops enter the sum. The full separated read at T is withheld from it. The calculation and direct read agree within 3 × 10⁻¹³ on all eight comparisons. The identity works for any sequence of disjoint matchings when the free prediction uses that same sequence. Reordering disjoint visits within a matching changes no reading. A different order at a shared endpoint can change the result.

Assume exact launch settings and free calibration, and error at most ε per raw pair probability. Opposite settings have squared norms summing to four. Each reconstructed amplitude therefore has error at most √(2D) ε. For the direct comparison multiply this bound by the sum of |F| on retained pairs. For the prediction multiply by √2 times the sum of |Wₜ| on tested contact pairs over all earlier counts. At ε = 10⁻⁵ both complex errors stay below .009 at count 60. The sum of the inward phase errors would be below .041 radians by the arcsine bound on an error disk. This would resolve their .061-radian difference. It need not resolve the tiny outward phases. The calculation assumes no particular sampling precision.

## Replay

Level 202 release `20261203-electric-seams-v1`, radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This reuses the Collider wiring and [head-on trial](../consensus/headon.json). All added comparisons are simulated. Omit `--mounted` to use deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.scatter --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_scatter.py
