# A bounded score for an unbounded oscillator

The [receiver](README.md) chooses one of eleven integer delays. This proof covers arbitrary mixtures, unrestricted occupations, and entanglement with unobserved lines. It assumes that the delay choice is independent of the input and the local electric comparison realizes its calibrated quadrature. The [finite step](../quantum_flight/PROOF.md) on the [registered pair](../confined_birth/README.md) supplies the rotation. An experiment using an unknown channel during the additional delay would need to establish this premise separately.

## The inequality used by the receiver

Use X with vacuum variance 1, f(x) = x² exp(−x²/2) and Fⱼ = f(X) rotated by 5j steps. Let A = Σ wⱼ Fⱼ with the [positive rational weights](bound.py) summing to one. Each Fⱼ lies between 0 and 2/e < .736. This upper bound follows already from the exponential series through order six. The weights are rounded coefficients of the normalized polynomial with roots R^(±10k), k = 1 through 5, reducing low-order coherences. Only the stored integers enter the certificate.

Write P for the projector onto number one. The three bounds proved below are

    PAP = 3P/(4√2),     (I−P)A(I−P) ≤ .36(I−P),     ‖(I−P)AP‖ ≤ .0041.

For one-quantum probability p, positivity and Cauchy bound the off-diagonal contribution by .0082√(p(1−p)), even on a purification. For every t > 0 and mean score S this gives

    S ≤ .530331 p + .36(1−p) + t(1−p) + .0041² p/t,
    S ≥ .53033 p − .0041.

Invert the first inequality using the lower confidence endpoint and each fixed t in [the replay](measure.py). Keep the largest lower bound. Use the upper endpoint with the second inequality. The [Lean file](Terminal.lean) checks these scalar rearrangements and the two scalar estimates used below. The oscillator identities and matrix enclosures are separate. Translating the oscillator origin before the same calculation conjugates both A and P by the same displacement.

## Exact low entries

Let |n⟩ denote oscillator number n. Between unnormalized coherent generators with arguments s,t the Gaussian integral gives

    ⟨s|F₀|t⟩ = [1/2 + (s+t)²/4] exp(−(s−t)²/4)/√2,

using s as a formal bra variable. Indeed integrate f(x) exp[x(s+t)−(s²+t²)/2] against a standard normal. Extract the coefficient and multiply by √(n!m!). For odd n+m the result vanishes. For 2l = n+m it is

    F_nm = (−1)^(m+l) (2l)! / (4^l l! √(2 n! m!))
           times (4l−1−(n−m)²)/(2(2l−1)).

This includes F₁₁ = 3/(4√2) and F₂₂ = 7/(16√2). Rotation multiplies the entries by phases depending only on n−m. All statements about probabilities are independent of a common initial choice of phase axis.

For n < 40 and m ≥ 192 put r = m−n. The ratio in magnitude from m to m+2 on a nonzero parity is

    (n+m−1)/(2√((m+1)(m+2))) times (1 + 4r/(r²−2r−4n+1)).

Here the first factor is below .60 and the second below 1.028 since r ≥ 153. The squared ratio is below 1/2. Thus the sum of squares in these forty rows from column 192 onwards is at most twice the corresponding sum for columns 192 and 193. The certificate bounds it by τ < 10⁻¹⁹. This controls the omitted columns of those rows only.

## Every higher input

Let L project onto numbers 0 through 39 and H = I−L. A higher vector can have a large score along one axis. Control pairs of different axes via the full Hilbert–Schmidt norm. For angles separated by α the two quadratures have commutator of magnitude 2|sin α|. In the first position representation the second is x cos α − 2i sin α ∂ₓ. Its delta-normalized eigenfunctions have constant squared magnitude 1/(4π|sin α|) by the Fourier integral. Since ∫ f² dx = 3√π/4,

    ‖Fᵢ Fⱼ‖²_HS = 9/(64 |sin α|),     α = 5(j−i) arg R.

From this subtract a **lower** bound on ‖L Fᵢ Fⱼ L‖²_HS. The remainder bounds the squared norm of H Fᵢ Fⱼ H because the four matrix blocks are orthogonal in Hilbert–Schmidt norm. To obtain the lower bound use the finite sum of F_nm R^(5(j−i)m) F_mk through m = 191, up to harmless exterior phases. Cauchy bounds the missing sum per entry by τ. The square roots of the remainder bounds are stored as `pairs`, indexed by separation 1 through 10.

For any unit vector v in H put s = ⟨v,Av⟩. Then s² ≤ ⟨v,A²v⟩. The diagonal terms obey Fⱼ² ≤ .736 Fⱼ, so their sum is at most d s with d = .736 max wⱼ. The other terms sum to at most T = 2 Σ_{i<j} wᵢ wⱼ pairs[j−i]. Integer comparison gives .28² − .28 d − T > .00075. Hence s ≤ .28. No restriction on the input above 39 has been used.

## Joining the ranges

On L excluding number one, write D for the compression of A and B for its block from H. The matrix D + BB†/.08 has norm below .36. To see this, bound D and B entrywise using the absolute values of the angular Fourier factors times |F_nm|. For B include columns 40 through 191. The omitted positive product has norm at most its trace, bounded by τ, so add τ times the identity to the product bound. The maximum absolute row sum of the resulting majorant is below .35809. For low vector x and high vector y, absorb 2‖B†x‖‖y‖ into ‖B†x‖²/.08 + .08‖y‖². Adding the high bound .28 proves the complement estimate. The squared off-diagonal norm in column one is the sum of its squared entries apart from row one, with the same τ allowance.

All entry and phase components in [bound.py](bound.py) are rounded toward zero in units of 10⁻¹⁴ by integer square roots. Powers use R = (11−i√203)/18. Each real or imaginary triple product loses at most three such units by telescoping. Before squaring the projected product entries the script subtracts this error over all 192 terms plus the omitted tail, flooring the magnitude at zero. For the averaged Fourier factors add three units to the truncated length to cover component rounding and the final square root. These are enclosures of a fixed inequality, independent of the observed scores.

## Generating the comparison trials

For coherent input amplitudes u,v the ratio of the score matrix element to their overlap is

    (1/2 + z²/4) exp(−z²/4)/√2,    z = q Rⁿ v + conjugate(q Rⁿ u) − offset.

For the sine trial the ratio is sin(z/2) exp(−1/8). Insert both diagonal terms and the two cross terms with the [return overlap and sign](../local_current/README.md#from-the-return-to-the-counts). Marking the address drops the cross terms. A point is drawn with the weighted mean score divided by .736. An upward sine sign has probability (1 + mean sine)/2. Conditional on the flags, Hoeffding and a union bound over 41 × (5 × 4 + 2) + 1 banks give the stated limits. The independent tests integrate actual oscillator wavefunctions against the two scoring rules.
