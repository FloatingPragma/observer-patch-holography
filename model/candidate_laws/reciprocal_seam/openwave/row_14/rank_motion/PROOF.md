# How to check the bounds

## What the operators measure

The [enrolment](../neutral_singlet_profile/closed-enrollment.json) identifies the ten cyclic contacts, leg and independent hand. It supplies addresses, not the released target. Number sites from zero at the leg. N and P have the same six colour stocks and four weak stocks in total. N has one upper among its three weak stocks, P one lower. Keep the other weak stock fixed at the leg. The sole vacancy can move. The terminal identity is the three fully alternating triples of [the earlier test](../return_threshold/README.md) read on occupied ranks. Between exchanges, compare the projector onto that whole subspace and keep the pass arm. A rank test must be reversible and erase the vacancy and intermediate words. Resolving each hole location every time would freeze transport. The source, phase comparisons, sharp gradient, holding and pass tests are supplied.

All electric readings below are in raw thirds. Exterior leg current is 3p, with p=0,1 for N,P. Ring current after site i is b plus the accumulated charge through i. Thus the closing reading b+3p and the leg give the correct difference at site 0 too. At a sharp launch the ring current has zero sum, which makes it a gradient, and the leg has no cycle. [apparatus.py](apparatus.py) finds 88 neutral and 69 positive examples among 252 weak placements times ten hole positions. In the seed lists 1 denotes any colour. Fill the six such places by two of each colour. Adjacent dressed exchanges reach every permutation while preserving the closing reading. They need not preserve zero cycle sum. The previous integer sectors and the balanced P sector use different sharp preparations. A high overlap of compact matter columns at different b says nothing about electric overlap.

The electric price of a seam with reading F is a F²/18. Every active contact has (I−swap)/2 and load penalty 8 on a vacancy wall. Closing, leg and face exchanges are parked. The [integer contraction](../triple_balance/measure.py) sums each bond separately over the three columns of squared norm 1296. The six interior contacts cost I each. At the first triple boundary the matrix times 18 is

    9 −1  0
   −1  9  0
    0  0  8

and at the second it is reversed. A gap removes its occupied contact. Every vacancy wall contributes 8.5 on the diagonal and −I/2 to the shape reached by a permitted vacancy hop. The flux on just that bond changes by the dressed swap. In the finite aperture there are ten hole positions h. The ten ring prices use the nine occupied prefixes and also prefix h, zero before adding b at h=0. Include the leg. The right endpoint minus left endpoint tilt is a[(b+3p)²−b²]/18. Equal pressures require b=−3/2 for P. N instead uses the independently quiet b=0. The balanced matrix has exact reversal symmetry on (h, minority index).

On the **conditional straight guide** move the returns away and keep their currents fixed. Subtract the common empty seam price within each sector. Let x be the leftmost occupied address and let g be the eight intervening vacancy counts. A prefix j between consecutive occupied ranks now costs a(1+gⱼ)(Fⱼ²−b²)/18. Retain both exterior walls. Hold Σg ≤ w by the same kind of unresolved pass test. Count each right hop and its adjoint once, including blocked-hop diagonal costs. A right hop of the leftmost stock changes x by one. Denote these entries by T, all others by B. A factor exp(ikx) gives H(k)=B+exp(−ik)T+exp(ik)Tᵀ. No charged stock is taken round a periodic boundary. Different cut coordinates for the same translation give conjugate fibres and the same curvature.

## Enclosing each line

[certify.py](certify.py) treats each reversal parity separately for the aperture and the entire momentum matrix for the guide. Removing the compact middle minority leaves the other two compact prices, diagonal, and a broken-shape block.

* A broken aperture shape has two walls costing at least 16 in load and at least five intact unit contacts. The rest is positive semidefinite, including every vacancy exchange paired with its diagonal. This holds after restriction to either parity. The squared norm of coupling to the compact block is 1/4.
* A broken guide shape has at least four walls and at most ten internal seam prices. Each electric excess is at least −1/8 for 0 ≤ a ≤ 1. This gives 32−10/8=30.75. Coupling has squared norm 1/2. Both coupling bounds are checked by their exact Gram matrices including the complex phases.

Take the smaller outer price less 1/10 for the aperture or 1/8 for the guide as τ. The code checks that the deduction times (broken floor − τ) exceeds squared coupling. Completing the square gives H ≥ τ on the complement of one coordinate. Thus the second eigenvalue is at least τ. For a proposed normalized vector with mean r < τ and variance V the lowest eigenvalue l satisfies

    r − V/(τ−r) ≤ l ≤ r.

Indeed the expectation of (H−l)(H−τ) is nonnegative term by term. The vector component off the lowest ray has norm at most √V/(τ−r). The real and imaginary trial entries are rounded at scale 10³⁰, then both normalized moments, inequalities and line differences use integers and fractions. Ordinary floating point proposes the vectors and gives the reported profiles. The bounds do not subtract floating eigenvalues. [Motion.lean](Motion.lean) checks the scalar steps including the signs of the inversions.

## Why this encloses an infinitesimal inertia

Let E(k) be the simple lowest line near zero and K(k)=E(k)−E(0). The negative hopping graph at zero is connected. Every shape can compact by moving an internal vacancy to an end, and the compact minority indices communicate. The real ground u can therefore be chosen strictly positive. Simplicity gives a local analytic eigenvector, chosen with positive overlap with u. Conjugation reverses k. The eigenvalue is even and each vector derivative is purely imaginary, so it has form i uⱼ fⱼ for real f.

For an oriented off-diagonal link i,j of weight −t, t>0, and displacement m=0 or 1, the trial vector with entries uⱼ exp(ik fⱼ) increases its Rayleigh price by a sum of 2t uᵢ uⱼ [1−cos(k(m+fᵢ−fⱼ))]. Define

    A(f) = 2 Σ t uᵢ uⱼ (m+fᵢ−fⱼ)².

For arbitrary real f the lowest gain is at most k² A(f)/2. For the derivative choice above the trial differs from the exact normalized eigenvector by O(k²). Its excess above E(k) is O(k⁴), by expanding the quadratic form H(k)−E(k) around its null vector. Thus C=E″(0) equals the minimum of A. **Using the minimizing f even at finite k** gives the lower as well as the upper certificate

    2K(k)/k² ≤ C ≤ A(any trial).

[curvature.py](curvature.py) uses tan(k/2)=1/1000, so k<.002 and 500000 K(k) is a rational lower bound. For the upper bound the phase trial is rounded at scale 10¹². Every ground amplitude is bounded above by the corresponding normalized trial modulus rounded upward plus 24×10⁻¹². This covers twice the certified off-line norm, less than 2×10⁻¹¹. Every coefficient is nonnegative. The receipt lists all amplitudes and phases needed to recompute this bound. The relevant ratio of small-impulse inertias for common momentum conversion with nonzero derivative and one common action clock is C_P/C_N. A sector-constant addition, including λQ, cancels identically.

## Finite readout and calibration tolerances

Use equal amplitudes of the low even and odd lines with their relative sign giving a left hole. The left-half minus right-half probability reads D(t)=D(0) cos(tΔ), since reversal interchanges halves. A neutral two-site hand with one vacancy has an exchange contrast sin²(t/2), insensitive to its common load cost. Use its unit exposure on the first branch and count repeated exposures. At step T=2³², the certified TΔ is in (0,π). Check the inferred frequency at two and three steps. Terminal snapshots read all ranks or reapply the compact spectral filter on separate copies. The latter uses the earlier occupied operator at the held b, up to scalars. Either parity can in principle be selected by resolving reflection and filtering each higher line at a half relative period, with a coherent phase reference and no retained parity bit, as in the [three-line construction](../triple_balance/README.md). We assume equalization and preparation of the pair. There is no demonstrated long-lived controller.

For a separate compact launch u with no doublet filter, take the normalized reflected compact low-line receiver v and orthogonal projector P onto the two lowest partners. The terminal amplitude at 2T has a computable part ⟨v, exp(−2iTH) P u⟩. The remainder has modulus bounded by √[(1−‖Pv‖²)(1−‖Pu‖²)] by orthogonality, unitarity and Cauchy–Schwarz. Use both signs of this bound before squaring. For the compact-low launch the remainder bound reduces to 1−‖Pu‖². Also test u with the earlier cyclic minority amplitudes (1, exp(2πi/3), exp(4πi/3))/√3. These bounds assume the same rank monitor, with all higher phases arbitrary. The reported numerical endpoints include a 10⁻⁷ amplitude pad for the vector and phase calculation and assume ideal terminal projection. The finite monitoring allowance is separate.

On the uncompressed nine-contact aperture the operator norm is bounded by 46. Nine exchanges cost at most 9, at most two walls cost 16, and ten ring currents of modulus ≤6 plus a leg of modulus ≤3 cost at most 20.5. Over a time step t/n the difference between projected exact and exponentiated projected action is at most (46 t/n)² by the two second-order integral remainders. Over n checks telescope the contractions. Any **joint** success probability changes by at most 2(46 t)²/n. The receipt gives a sufficient n at 3T, not a measured lifetime or shot count.

To test return drift, translate all nine ranks through the hole on a separate copy, compare an electric-only dwell against no translation, then undo. Internal prices cancel for every word. For P write g=a(b+3/2). Quadrature probabilities are (1+cos φ)/2 and (1+sin φ)/2 with φ=2ʲ g/3. For b between −2 and −1 the first phase is small. Matching the zero display with 14-bit rounding then requires |φ| ≤ asin(2⁻¹⁴). Doubling from a passing phase stays on that branch, so the same bound applies at every passing stage. Strict inequality at j=32 suffices for all and avoids rounding ties. A full-period alias fails earlier. This tests **ideal probabilities** with stated rounding. Finite counts and phase noise need separate budgets.

At fixed nominal initial and terminal matter columns, removing the common quadratic scalar in the shifted current leaves a diagonal drift of norm ≤13|g|/9. The difference of the two integer-return matrices gives the exact slope. Integrating the propagator difference bounds every probability change at 2T by 4T·13|g|/9. This covers leakage to all thirty lines. The additional two-mode diagnostic is only a sensitivity estimate. Nonzero bias still destroys exact translation symmetry on an infinite guide.
