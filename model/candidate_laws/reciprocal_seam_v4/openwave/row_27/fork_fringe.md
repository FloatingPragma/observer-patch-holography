# Do two delays on one fork measure a distance?

**Holders 1 and Y can reject a single coherent transfer through 2 without synchronizing their carrier phases.** On a symmetric preparation the transfer separates at every frequency, which itself conflicts with the proposed straight distances. On the moving neutral preparations this separation fails. A control with unchanged release stress and unchanged prompt readings also moves the new signal.

[Four routes](fork_fringe.json) · [Calculation](fork_fringe.py) · [Direct generator checks](test_fork_fringe.py) · [Earlier sharp echoes](tree_reply.md)

## 2a · Two appointments at the same receiver

Use the [1235 fork](tree_reply.md) at Level 202 r13952, release 20261203-electric-seams-v1, shot zero, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups. Start the colour at X, Y empty, with the eight F,R,V₀,U arms. Repeat (45,3X,2Y), (56,23), (34,12). Count local continuing writes including waits from the matched release. Supply the same stopping rule, parked exterior and reversible [booked rotations](turn_phase.md) on fresh copies.

Sender 2 or 5 checks for the colour. Keep failures. At a leaf use the first possible reception and the next contact, three writes later.

| Sender and ready write | Holder 1 | Holder Y |
|---|---|---|
| 2 at 8 | 9,12 | 10,13 |
| 5 at 6 | 12,15 | 13,16 |

All rates include readiness. On one bank measure early presence P and the two successive outcomes hit–hit D and miss–hit H. On another, replace the early measurement by the rotation at quarter index k. Read presence of any colour at the later appointment, with rate rₖ. If A and B are the early-hit and early-miss alternatives ending at the receiver, then

    rₖ = D + H + 2 Re[(.6 + .4 iᵏ) ⟨B,A⟩],
    R = ⟨A,B⟩/D = [r₀−r₂ + i(r₁−r₋₁)]/(1.6 D).

The two opposite sums agree. The rotation acts trivially on the neutral letters. Between the two looks a leaf has only one further contact. The modulus of its retention amplitude is therefore measurable as h = √(D/P), here .70711 within .00001 on every arm. Use the near sender to calibrate h at each leaf.

## 2b · A necessary comparison

Suppose a single coherent amplitude enters the fork at 2 just before each 12 contact, with neither leaf initially carrying the visitor colour and fixed linear scalar gates. Collect the incoming amplitudes for sender s in a power series Xₛ(z), one power per period starting at the first such contact. Feedback from either leaf may enter later coefficients of Xₛ. The output series at the leaves obey

    (1−z a₁) Uₛ₁ = b₁ Xₛ,
    (1−z aᵧ) Uₛᵧ = bᵧ Xₛ + z c Uₛ₁.

Indeed the 2Y turn immediately follows 12, so it can also receive the previous amplitude held at 1. The constants include wait phases, with |aⱼ|=hⱼ. Both output series factor into a sender and a receiver term. This rank-one identity survives arbitrary scalar filters per sender or receiver. It holds as a series and at every regular frequency. Wherever phases are defined their alternating sum and its frequency derivative cancel. A separate direct-wave hypothesis with phase k times straight distance and changing k would require d₅₁−d₅Y−d₂₁+d₂Y=0. The [shared colour distances](tree_reply.md#2b--an-endpoint-control) miss by more than 1.24.

Only the first two coefficients are needed. Allow even an arbitrary mixture of incident sequences, using vector coefficients for Xₛ with squared weights given by the mixture probabilities. Keep the same scalar transfer on every component, in a common frame for any passive memory. Under this hypothesis A=aⱼ Uₛⱼ[0] and A+B=Uₛⱼ[1]. Writing Uₛⱼ=Cⱼ Xₛ gives

    aⱼ(1+Rₛⱼ) = ⟨Uₛⱼ[0],Uₛⱼ[1]⟩ / ‖Uₛⱼ[0]‖²
               = Cⱼ[1]/Cⱼ[0] + ⟨Xₛ[0],Xₛ[1]⟩ / ‖Xₛ[0]‖².

Subtract the two senders at each receiver and take moduli. The held prediction is

    Δ = h₁ |R₂₁−R₅₁| − hᵧ |R₂Y−R₅Y| = 0.

This needs the sharp checks and rotation to address the same amplitudes. An unknown phase of aⱼ drops out. A memory affected differently on the two local paths need not obey this rule.

* In a separate calibration prepare the equal coherent sum of all 35 placements of three uppers in the seven neutral seats, now including Y. Neutral turns fix the symmetric sum. A visitor hop maps it bijectively onto the sum at the new position. Electric prices depend only on visitor position. Thus the scalar equations apply exactly. The computed |Δ| is below 10⁻¹².
* The eight original arms give Δ between .01468 and .02109. Even at 2→1 alone |⟨A,B⟩|²/(DH) is below .35 instead of the pure scalar value one. Mixing incoming waves can reduce that overlap, but cannot account for Δ with the common scalar transfer.
* Use I/20 ± L/40 with L exchanging 000444 and 444000 and zero elsewhere. Every proper subset of the six neutral letters agrees at release, including all [local stress readings](../row_23/neutral_stress.md). Both readiness rates and all P,D agree within 10⁻¹⁴. Δ is .0172792 and .0183210. The later neutral histories are free to differ.

For absolute error ε≤10⁻⁸ per joint rate, D>.00024 and |R|<2.4 give a ratio error below 18,000ε. For the near calibration P>.02 gives h error below 150ε by the difference of squares. Thus the Δ error is below 75,000ε. The eight nonzero tests resolve at this allowance. Use ε≤5×10⁻⁹ to distinguish the last two arms. These are required precisions with ideal phase settings.

The phase check uses no conversion of continuing writes to proper lengths. The same registered visits produce the discrepancy with no change of schedule or imposed metric. A shear interpretation would require an independent calibration of the material channels and identification of the same signal and source in the spatial survey. This experiment does not test every scalar detector or supply those calibrations.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.fork_fringe` from RER.
