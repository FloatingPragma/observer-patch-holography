# Three colour reports measure the response of one exchange to the preceding one

**D, G and H can predict the sign of a later transfer from one local setting each.** Every two-holder marginal at the first stop can agree while this sign reverses. The native transfer saturates a bound from the preparation and two odd rates. Its magnitude and sign then determine every reading of the three colours at that stop.

[Calculation](action_flow.py) · [Expected frequencies](action_flow.json) · [Independent checks](test_action_flow.py) · [Contact action](colour_action.md)

## 2a · A shared reading

Use the [registered guide](colour_ruler.md) in release `20261203-electric-seams-v1`, Level 202 `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. D, G and H are 1549354381, 1549354373 and 1549354375. This is a calculated follow-up. Use three equal-charge colours, the same exterior and the [product lottery](relay_entropy.md) with initial GH odd fraction p. At local mark 0 before DG, D sends an independently uniform colour name. DG then GH give marks 1 and 2, counting continuing records. Use fresh trials for incompatible questions.

At 1 forget the input name. D measures X, G measures Y and H measures Z. In the 0,1 subspace the positive rays are respectively (1,1)/√2, (1,i)/√2 and (1,0). Score the orthogonal ray −1, and colour 2 zero. Keep all 27 words. Call the mean product T. On copies continuing to 2, compare H's name with the input D kept privately, giving the match rate F. Also compare each pair's odd fraction, 1 minus twice the match frequency in a common random choice of the four bases.

Let Δ be the DH odd fraction minus the DG odd fraction at 2. At 1 imagine adding phase exp(−iθ P_DG), where P is the odd projector. Write s for the GH odd fraction there. The measured response to this phase at zero is

    ∂θ s = Δ/2 = 3T = 1−2F.

The first equality holds on arbitrary three-colour inputs to the second visit. The others use the calibrated preparation and first visit. Multiplying by π/2 gives the derivative of the GH exchange action in radians. **No additional phase is needed to measure the derivative.** It follows from the native second visit. The common electric contribution cancels.

| p | s | T | Δ | F |
|---:|---:|---:|---:|---:|
| 1/6 | 1/4 | 1/36 | 1/6 | 11/24 |
| 1/3 | 1/3 | 0 | 0 | 1/2 |
| 1/2 | 5/12 | −1/36 | −1/6 | 13/24 |

**Controls.** Reverse the phase of DG alone, or mix the two signs equally, equivalent to a fair choice between leaving and swapping. These are comparison channels. For mean sign λ, the native value being +1, T and Δ scale by λ and F−1/2 does likewise. Every reduced pair at 1 agrees after forgetting D's label. The outer settings separate the three controls for absolute errors below 1/72 in T or 1/48 in F. The middle setting alone cannot separate them.

## Why two later pair readings suffice

Write A, B, C for the swaps DG, GH, DH, and Γ=i[A,B]. At mark 1 the calibrated triple is

    ρ = L + λ(1−3p)Γ/72,     L = [(1+p)I + (1−3p)(B+C)/2]/36.

Expand the first turn (I+iA)/(1+i) on a uniform D and the GH lottery. Each partial trace of Γ over one holder vanishes. Its trace against X⊗Y⊗Z is 4, so T=λ(1−3p)/18. Conjugating (A−C)/2 back through the second turn gives Γ/2. The phase derivative of the GH odd effect is i[P_DG,P_GH]=Γ/4. For F, keep a pure input ray at D. The leaving and swapping alternatives give matches 1/3 and 2/3. The interference term vanishes on the I part of the GH lottery. Expanding both turns against its (1−3p)B/12 part gives λ(3p−1)/12. The tests also send the twelve registered port rays.

Put d=p−1/3. The sum of the DG and DH odd rates is unchanged through GH and equals 1/3+s. Hence DG at 2 has odd probability 1/3+z/4, where z=d−12T=d(1+2λ). With uniform D, common colour rotation symmetry fixes the complete remaining DG distribution from this one parameter. If H is replaced unconditionally and all other holders began independently uniform, z is all that can survive of d and λ in the subsequent colours. A retained first tag or a conditioned outcome changes this statement.

## Sharp bound without a model of phase loss

Assume only that the first local operation on the closed triple does not increase its purity, as for any mixture of unitaries. Keep the native second visit. For any resulting σ giving the two odd rates GH=DH=s=(p+1/3)/2, the measured Δ obeys

    ‖σ−L−ΔΓ/24‖²_HS ≤ (d²−Δ²)/12.

Indeed tr Γ²=48 and Γ is orthogonal to I,B,C. The two rates give tr L(σ−L)=0. The launch purity exceeds tr L² by d²/12. Subtract the squared norm of the projection onto Γ, namely Δ²/12. With rate errors b and c relative to s, add (1−3p)(b+c)/18 to the right. Thus |Δ|≤|d| for the exact rates. Saturation fixes σ and hence the entire set of predictions for this triple. A replacement from outside could give I/27+Γ/64 at p=1/3, with all three rates unchanged but Δ=3/8. It violates the purity condition.

## Which entropy detects the response?

At 1 the binary entropy of the GH sign has the same source derivative ln(2)/2 at p=1/3 for all controls. Its mixed derivative with respect to θ and p is −λ ln(2)/2. The complete XYZ word gives a separate entropy test. Only the eight nonzero products change with λ, each by its sign times T/8 relative to L. Their total probability is w=(3−p)/9. Thus the observed entropy loss from λ=0, in nats, is

    w [ln 2 − h((1+T/w)/2)] ≥ T²/(2w),

where h is binary entropy. This follows by grouping the four equal probabilities of each sign and using −h″≥4. The other nineteen outcomes are retained. Opposite signs have equal entropy but opposite action response. The sign itself is needed.

**2b · Scope.** The action parameter is a contact phase. The result needs no global clock. Conversion to a variation of proper duration or spatial strain, the identification of a proper region, and the relation of its boundary to these readings remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.action_flow"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_flow"
~~~
