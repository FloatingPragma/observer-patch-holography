# Shared calibration and all-wait bounds

[Results](README.md) · [Rational transfer](transfer.py) · [Recoil comparison](recoil.py) · [Amplitude bounds](all_wait.py) · [Trial vectors and station readings](read.py)

## Winding and the stationary profile

With duty a and left and right contact fractions L,R, subtract the middle diagonal of the [three-line operator](../triple_balance/README.md) in units of 1/18. The neutral outer prices are 9a−1−3L+18ab and 9a−1−3R−18ab, and both couplings to the centre are −1. For |b| ≥ 1/2, 1/2 ≤ a ≤ 1 and L,R in [0,1], the nearer price d is at most −1, the farther e at least 5. The positive lowest vector (u,1,v), in that order, satisfies

    u(d+u+v) = v(e+u+v) = 1.

Thus v < 1/5 and u²−4u/5 > 1, implying u > √2. The exceptional weak lies in the centre with probability below 1/3. Subtracting 1/3 gives a negative centre charge. A balanced P requires b²=(b+3)², hence b=−3/2. With faces parked every written current is an integer, so a reversible swap word cannot take a positive-centre stationary N ground line to this balanced P sector. A changed return preparation, coherent sector reference or active face drive needs its own comparison. The proof concerns the stationary source, without internal vacancies.

## Recovering the motion independently

Label the compact shape 0. A single vacancy after rank j gives shape j=1,…,8. In each shape keep the three possible minority triples. At fixed minority all 27 weak positions are equiprobable, because each triple alternates. For every prefix j compute the mean of (b+q₁+…+qⱼ)² over these placements. On the balanced guide each exterior price is b². Subtract that constant on each bond, multiply by a/18 and include the eight interior bonds, counting bond j twice if it contains the vacancy. This subtracts no species-dependent price from a cross-sector difference. We only compare gains within each preparation.

The compact contact sum in eighteenths is the [measured matrix](../triple_balance/readings.json) with diagonals (125,126,125) and adjacent entries −1. A gap removes its contact. A contact inside an alternating triple costs 18. The first intergroup contact has diagonals (9,9,8) and a −1 between the first two alternatives, the second is reflected. To see the split, the two adjacent weak positions meet with probability 1/9. A like weak pair then exchanges trivially. An unlike pair interchanges the minority groups. The colour-colour swap expectation vanishes for the antisymmetric three-pair colour singlet. These contributions also follow by contracting the dressed swaps in the [source calculation](../triple_balance/measure.py). The two exterior walls cost 17 together, and a gap adds 17 in load and diagonal exchange. These rules give the nine three-by-three blocks Hⱼ. Each gap hop restores the rank labels with matrix −I/2. One turn translates the whole group by one site.

A three-vector vⱼ on this cycle obeys

    vⱼ₊₁ = 2(Hⱼ−E)vⱼ − vⱼ₋₁,     vⱼ₊₉ = z vⱼ,    z = exp(i k).

The nine-step transfer T is a product of real symplectic matrices because each Hⱼ is symmetric. Its characteristic polynomial is reciprocal. Divide by z³, put x=z+1/z=2(1−t), t=1−cos k, and write a₁,a₂,a₃ for traces of T,T²,T³. The zero test becomes

    x³−3x − a₁(x²−2) + (a₁²−a₂)x/2 − (a₁³−3a₁a₂+2a₃)/6 = 0.

Each coefficient in t has degree at most 27 in E. The checker reconstructs it from 28 exact integer-energy evaluations by forward differences. It bisects the lowest zero to width 10⁻⁶⁵. To see this is the first zero, delete the compact middle coordinate. The two remaining compact entries have no mutual coupling. Let τ be their smaller diagonal less 1/8. Row sums put the broken-shape block above 123/4 even with both adjacent hops. The squared coupling norm to it is 1/2 because the two outgoing shapes are distinct. The checker verifies (123/4−τ)/8 > 1/2. Completing the square and interlacing put the second line above τ. Opposite determinant signs at 0 and τ isolate the only lower line. Negative k conjugates the same comparison.

## A ruler-independent shell test

Write Mᵢ for rest energy and Kᵢ for the gain. A joint [record mass shell](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) requires Kᵢ(Kᵢ+2Mᵢ)=s, with s=(cp)² common to participating bodies at the same setting. For y=K_P > x=K_N > 0 one has M_N > M_P. Since

    d log Kᵢ / d log s = (Kᵢ+2Mᵢ)/(2Kᵢ+2Mᵢ),

the derivative is larger for N than P. Hence y/x must decrease as x increases. The conclusion does not assume differentiability of the calibration as a function of the dial. It concerns the shell itself as a function of s.

At both duties the first two gain ratios increase. Solving x M_N−y M_P=(y²−x²)/2 on the first two dials forces negative rest energies. Keeping even these values, the squared-momentum discrepancy at the third is strictly negative. Fitting N or P separately against the exact single-stock gain t forces a positive but different mass for the same reference and a positive discrepancy on the held dial. The [test](test_shared.py) recovers a compatible pair 5,3 with unequally spaced settings and rejects a changed third gain.

Let r₁,r₂ be the ratios. A relative error δ on each of the four gains preserves the exclusion when r₂(1−δ)² > r₁(1+δ)². The receipt verifies directed bounds allowing 6.13606 × 10⁻¹⁶ at full duty or 3.23158 × 10⁻¹⁶ at half duty. Real hand, impulse and return errors would need a common budget at that scale. The ideal spectral model alone resolves these differences.

The transfer polynomial f(E,t) has a simple lowest zero. At rest, with K=A t+B t²+…, implicit differentiation gives

    A = −f_t/f_E
    B = −(f_tt/2 + f_Et A + f_EE A²/2)/f_E.

Rational interval evaluation on the isolated rest root gives A_P>A_N>0. The strictly positive difference B_P/A_P−B_N/A_N exceeds 4.18689 × 10⁻¹⁴ at full duty and 2.20504 × 10⁻¹⁴ at half duty. Thus the ratio starts by increasing. Even on an arbitrarily small interval a single exact positive shell fails. Leading curvature alone is still a relative inertia under a common linear calibration at zero.

## Retaining every frequency after the kick

Obtain complex trial columns independently by diagonalizing the 27-coordinate Hermitian problem and rounding components to a grid of 10⁻¹². The checker reconstructs the rational matrix using z=(99+20i)ⁿ/101ⁿ. It checks the squared norm to 10⁻⁹, the relative residual norm below 10⁻¹⁰ at the lower spectral bracket and the separation from τ above 0.1. Each trial is therefore within 3 × 10⁻⁹ of a suitably phased unit lowest vector.

The kick on nine equal loads multiplies each shape by exp(i k X) where X is its centroid relative to the leftmost rank. Discard the common four-site phase. A gap g adds (9−g)/9, and the compact shape adds zero. The checker verifies a rational unit phase w with argument in [0,0.08] and |w⁹−z| < 10⁻¹⁰. The intended ninth root is in that interval. The ninth power enlarges the chord on this arc, so every required factor through power eight is accurate to 8 × 10⁻¹⁰. The returned distance bound includes the two trial errors and this phase error. Unitary propagation keeps the distance between the kicked vector and the suitably phased low line unchanged at every wait. The monitor and one-gap restriction remain in the evolution. No outgoing line is rejected.

For minority i and gap g let cᵢg be the resulting amplitude. End the exposure before reading the gap on each copy. In the [joint reading](../return_threshold/PROOF.md#independent-fragments), six within-group edges per assignment give 6. Two minority exchanges have quadrature lengths proportional to |cᵢg cⱼg|. The bookable transpositions restore intermediate holders and do not change the gap. Use weights w=(8,1,8) across all gaps, chosen from the rest probabilities as a common integer approximation to inverse square roots. The additional score is

    Σ_g Σ_{i≠j} wᵢwⱼ |cᵢg cⱼg| / Σ_g Σ_i wᵢ² |cᵢg|².

For a lower bound keep only compact contributions to the numerator, subtracting the distance bound from each modulus down to zero. In the denominator add it to each marginal vector norm. The ceiling 7 for mixtures of independent rank fragments applies separately at every gap with the same weights, hence also after summing numerators and denominators. It requires the fixed counts and eligible words of the source comparison. No statement about entanglement of arbitrary spatial fragments follows.

For N the charge per site in a given minority component is +2/9 e in that group and −1/9 e elsewhere. For each shell sum positive and negative contributions separately. In units of e/9 their square roots are norms of diagonally weighted vectors. Each shell has at most two sites, so the operator norm is at most two. Subtract twice the distance bound from the intended sign's norm down to zero and add twice the bound to its opponent. The difference of squares divided by nine encloses the signed margin from below. The last shell is small because it requires a gap. Every resulting margin is positive.
