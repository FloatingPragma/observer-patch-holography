# Reading one sign and retaining all outcomes

Use the [earlier response calibration and bounds](../PROOF.md). Fix the appointment before the run. Let U be the 26 by 2 predicted complex isometry there. On a matched copy record the 26 gradient-subtracted electric readings E. In the calibrated real mode basis x = √σ W E. The common positive scale cancels in the sign comparison.

## One detector for all choices

Form the real polar decomposition √2 [Re U, Im U] = VH, with VᵀV = I₄. Every trial supplies the same four real sums y = Vᵀ x. The reference owner measures the transpose of any traceless qubit observable P with eigenvalues ±1. After learning P, guess the sign of yᵀ A y where

~~~text
A = [ Re P    Im P ]
    [−Im P    Re P ] .
~~~

This real symmetric matrix has two eigenvalues of each sign. Compare the sums of squares in the two planes. The choice affects only the arithmetic. An ideal continuous meter has ties with probability zero.

In the ideal Bell target the two conditional one-quantum densities, relative to standard real Gaussian measure, are |xᵀ U v|² for the two eigenvectors v of P. This follows by applying a single creation operator to the Gaussian in the electric representation. Their difference is xᵀ Re(U P U†) x = yᵀ H A H y/2. Each sign has prior 1/2. The success probability is therefore

~~~text
b = 1/2 + E_gaussian[sign(yᵀ A y) yᵀ H A H y]/8
  = 1/2 + tr(A H A H)/16 ≥ 1/2 + √det(H)/4.
~~~

Indeed the two squared lengths are independent chi squares with two degrees of freedom each. The fraction in the first plane is uniform on [0,1] independently of their sum of mean four. Hence E[sign(yᵀ A y) yyᵀ] = A/2. The matrix H¹ᐟ² A H A H¹ᐟ² is positive with determinant det(H)². The arithmetic-geometric mean inequality gives the bound.

For an actual joint preparation of squared overlap ≥ p with the ideal target, let a be the actual success probability. Purify and split the overlap on success and failure of this same test. Cauchy–Schwarz gives √p ≤ √(ab) + √((1−a)(1−b)). Where b+p>1 this yields

~~~text
a ≥ (√(bp) − √((1−b)(1−p)))² .
~~~

Use the lower b above, allowing 10⁻⁶ numerical error in √det(H), and p from each corrected bank separately. At 150 and 1,024 the results exceed 0.57629 and 0.57410. The earlier [three sign means](../../electric.json), in the same preparation, are (−0.06138852643, 0, 0.01076247730). A fixed guess has success at most half of one plus half the length of this vector, below 0.5313 even allowing 10⁻⁴ error on each mean. This comparison assumes unchanged reference statistics at the new appointments.

## Prediction from the three openings

For each pair of coherent histories i,j multiply the overlap Mⱼᵢ by the probability of a positive guess under a standard normal with mean z = uᵢ + uⱼ*, where u denotes Vᵀ applied to the rotated coherent displacement. Multiplying the two electric wavefunctions completes the square to this Gaussian times their overlap. Orthogonal coordinates are integrated out. For real z set

~~~text
a = zᵀ(I+A)z/4,      b = zᵀ(I−A)z/4.
~~~

Each squared length divided by two has a gamma distribution of shape j+1 mixed with Poisson weights of mean a or b. Expand its Laplace transform exp(−a t/(1+t))/(1+t). The conditional fraction in the positive plane for counts j,k is beta(j+1,k+1). It exceeds half with probability Σᵢ₌₀ʲ binom(j+k+1,i) / 2^(j+k+1). Sum against exp(−a−b) aʲ bᵏ/(j! k!). Both the integral and series are entire in the four components of z by domination on compact sets. Thus the same formula applies for complex means with ordinary transposes. Through total degree ten the omitted tail is bounded by exp(2r) r¹¹/11! for r = |a| + |b|. After weighting, this is under 10⁻¹⁴ for each listed sign comparison. Numerical arithmetic is separate.

The signed reference factor is Lⱼ† Pᵀ Lᵢ, where Lᵢ is the column of two reference amplitudes for history i. Success equals 1/2 plus the normalized sum of this factor times Mⱼᵢ times (positive probability − 1/2). To cover **every direction**, put P = n·(X,Y,Z) with real unit n. Keep terms with j+k ≤ 2 in the centred beta sum, retaining the common exponential. This gives

~~~text
exp(−a−b) (a−b) (1/4 + 3(a+b)/16).
~~~

Only a−b depends on direction and it is linear. With the linear reference factor this gives nᵀ G n. For the missing terms use r ≤ ‖z‖²/2 by orthogonal projection. Each centred probability has magnitude at most 1/2, giving a tail ≤ exp(2r) r³/12. Multiply by |Mⱼᵢ| ‖Lᵢ‖ ‖Lⱼ‖ over the launch normalization and sum. [The calculation](predict.py) adds 10⁻⁷ allowance for numerical errors and uses the extreme eigenvalues of the real symmetric G. These are conditional numerical bounds. The [other integration](test_read.py) uses real electric wavefunctions directly and checks each specified axis to 0.004.

## What a supplied Bell comparison would do

The earlier p ≥ 0.972343 is a **joint** overlap. The following conclusions require no coherent collector to derive. Actually recovering a qubit at a station would require more apparatus.

Purify the launched reference and field as x. For the target Bell pair Φ between the reference and the two one-quantum modes choose a unit environment e so that y = Φ ⊗ e has ⟨x,y⟩ = √p. Here p is the true squared overlap. Then ‖y−√p x‖² = 1−p. Any filter F on the reference with ‖Fy‖ = 1 and ‖F‖² ≤ 2 gives squared distance from Fy to the span of Fx at most 2(1−p). Thus conditioned on its occurrence the fidelity to the target, even keeping the partner, is at least 2p−1. This uses squared overlaps. Discarding the environment only weakens the requirement.

For any unit qubit v, take F = √2 times the bra of its complex conjugate. The target is the one-quantum wave Uv. For the reference effect F†F/2 the ideal probability is 1/2. By the binary comparison above the actual probability is at least 1/2 − √(p(1−p)) > 0.336. The conditional match is at least 0.944686. The fidelity bound is sharp from p alone. With the first sign having probability q = f/(1+f), put the first target mode and vacuum in superposition with weights f and 1−f on that sign. Put the second target mode on the other sign. Align the amplitudes coherently. Then p = (1+f)/2 and the first conditional match equals f.

For an **independent** input qubit and partner use any purification with coefficient matrix D in partner then input order, tr(D†D) = 1. Take the four Bell vectors (Pⱼ ⊗ I) Φ₂ on input and reference, Pⱼ = I,X,Y,Z. Contraction on outcome j gives Fⱼ x/2, with Fⱼ = √2 D overline(Pⱼ) acting from reference to partner. Then Fⱼ y is the unit ideal signal and partner, with the known frame U Pⱼ† on the qubit. The squared norm of Fⱼ is at most 2. The outcome probability ‖Fⱼ x‖²/4 exceeds 0.168 by the same binary argument. The match is at least 2p−1 for **each** outcome, including for an input entangled with its partner.

Since Σ Fⱼ†Fⱼ = 4I, the outcome-weighted match is at least Σ |⟨Fⱼ y,Fⱼ x⟩|²/4 ≥ |⟨y,x⟩|² = p. With a maximally entangled input each outcome occurs with probability 1/4 and has fidelity exactly p. Forget the Bell outcome and the trace-preserving operation on input and reference leaves the radiation marginal unchanged. Interpreting the target requires the classical answer. The source selection still occurs before any independent input is introduced.

## Scalar verification

[Sign.lean](Sign.lean) checks the common 57.4%, 33.6% and 94.4686% implications. For its first hypothesis on the test, suppose the actual sign success a were at most 0.574. The displayed bound on a gives √a + √((1−p)(1−b)) ≥ √(pb). Square, then use p+b−1−a > 0 before squaring again. For the flag the binary effect at ideal probability 1/2 gives (q−1/2)² ≤ p(1−p), by counting either sign. The Lean file starts from these scalar inequalities. The operator and instrument arguments are above.
