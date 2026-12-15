# Can repeated contacts pay for a charged pair to separate?

**For one positive and one lower between opposite unit fluxes, each fixed unmonitored stop through 10⁷ continuing records has probability below 1.8 × 10⁻¹⁷ of separation beyond 323 links.** This uses alternating contacts on a repeating line, or enough padding to keep both ends out of reach. It includes every meeting and either ordering. Mean net switching work is less than 12.087 radians per record above launch. At arbitrary ages n the upper bound grows at most as O(log⁷(2+n)). This excludes even a small fixed fraction escaping at any positive power of n. It allows slower separation.

[Six-holder measurements and bounds](work_cycle.json) · [Interval calculation](work_cycle.py) · [Native checks](test_work_cycle.py) · [Full nine-stock question](one_escape.md)

## 2a · A cut where the centre costs nothing

Use the [same N and P inventories](escape_work.md) in a **new sharp preparation**. In thirds of charge C is +1 and L is −3. Park the companion and the other seven mobile stocks. Arrange one C to the left on N or four C on P, with all other parked mobile stocks to the right. Including the companion, the incoming cut is +1. Enrol only the vacant interval containing the live C and L. The outgoing cut is −1. Either ordering gives magnitude two on the d links between them. Subtracting one electric rung per enrolled link leaves exactly **d/36**, independent of translation. A fixed exterior drops out within this sector. The distinction between colours can be left unread.

Use [registered visits](../../SPEC.md#the-local-comparison), with faces parked. Each holder counts continuing writes from release on a supplied alignment. On fresh trials compare the two terminal occupied places, electric squares and active odd signs. Take all attempts, without reading the locations in flight. The active price H is electric plus π/2 per mean odd sign. Compare H just after the last visit with H at launch on the first matching. Each visit preserves its own H, so the difference gives [cumulative signed switch work](switch_receiver.md). At most two live bonds contribute. For adjacent launch,

    |mean net work| ≤ (mean d − 1)/36 + π.

This bounds neither peak supply nor the cost of preparing and parking the other stocks.

**Actual short chart.** Take slots 346…351 on the [Level 202 path](neutral_reach.md), radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. With only these contacts enrolled the recorded priorities 15,14,27,9,13 give 12,34 then 01,23,45 in local numbering. Launch C at 1557804394 and L at 1557804405 (2 and 3). At write two their mean separation has increased from 1 to 2.249883. A reversal at the central bond occurs with probability (1−p)²/2 where p is the first single transfer rate. The electric price rises by .034719 while the total drops by .168600. Beginning and ending prices accurate to .01 each would distinguish both signs.

**Control.** Replace the live L by a second C of the same colour. Set the entering cut to −1 using CCL on the left on N or CC on P. The outgoing cut is +1 and the interior is zero. The same two writes give 2.249987 links but the electric price falls by .011574. Accuracy .004 per electric mean would suffice. This controls the price sign. The CC slopes ±1/108 also admit the asymptotic argument below, with different constants, so the slow separation alone does not identify attraction. These are simulated means, with no assumed sampling precision. The short comparison checks the generator and charge accounting. The longer proof supplies an alternating extension. It makes no prediction for the seven-layer order on the full path or the length of archived clocks.

## 1 · A bound that survives every collision

Away from an active collision, order the two places x<y. The energy (y−x)/36 separates into slopes b=−1/36 on the left and +1/36 on the right. The free comparison is a tensor product on two unrestricted lines. Keep a separate label for CL or LC. The product agrees with the physical step except at an occupied active bond. There the physical result stays adjacent and the product also has both outputs on that bond, possibly coincident or reversed. Thus the whole discrepancy has support |x−y|≤1. This observation avoids selecting any history of last encounters.

### One slope

Use g=π/4, w²=g²+b²/4, s=g sin(w)/w, r=√(1−s²), c=exp(−ib/2)(cos w+i(b/2)sin(w)/w). Use R for an amplitude on the left of an active bond, L for one on the right. They denote positions in the matching, independent of stock. After each write the matching flips. Express the physical components in the basis diag(1,ic/r) and strip the common phase i exp(−ig). Direct [two-site exponentiation](test_work_cycle.py) gives

    (U R)ⱼ = exp(−ibj) [s exp( ib/2) Rⱼ₋₁ + r Lⱼ],
    (U L)ⱼ = exp(−ibj) [−r Rⱼ + s exp(−ib/2) Lⱼ₊₁].

This unitary on two components per site includes both starting parities. For eigenvalue i take

    r Lⱼ = i exp(ibj) Rⱼ − s exp(ib/2) Rⱼ₋₁,
    Rⱼ₊₁ + Rⱼ₋₁ = −2 exp(−ib/2) sin(bj) Rⱼ / s.

The recurrence is compatible with R₋ⱼ=(−1)ʲRⱼ, including at zero. Start with R[D]=1, R[D+1]=0, recurse back to zero, reflect and set R to zero outside [−D,D]. Compute L including site D+1. The normalized vector has residual norm ≤2s/(r max |Rⱼ|), solely in L at ±(D+1).

Translating by h multiplies the eigenvalue by exp(−ibh). Multiplication by (−1)ʲ diag(1,−1) anticommutes with U. Assemble the normalized columns of both signs and all translates in V with diagonal phases Z. For each row at most four residuals overlap. If each has norm ≤ε then ‖UV−VZ‖≤2ε by Cauchy–Schwarz. The columns have support [h−D,h+D+1]. The two numerical certificates enclose all distinct phase chords on overlapping supports above 1/500. By unitarity two distinct columns then overlap by at most 1000ε, since applying U to both preserves their inner product. Consequently

    ‖V*V−I‖, ‖VV*−I‖ ≤ η = (8D+6)·1000ε.

The first follows from absolute row sums. For the second, V is convolution with two columns per centre, hence a square two-by-two Fourier multiplier with the same singular values in both products.

### Return to the physical pair

Apply V* on each line, retaining label order as an extra channel. Write A for this tensor product and M=1+η ≥ ‖V‖. The one-line error ‖V*U−ZV*‖ is also ≤2ε by unitarity of U,Z. On the two lines the corresponding error is ≤4Mε per step. The mode-centre separation greater than 2D+2 has zero amplitude initially. The diagonal phases cannot mix this sector with its complement. **At every write A maps the entire contact discrepancy outside this distant sector**, by the support of its columns. Thus its norm in the sector after n steps is ≤4nMε, without any assumption about encounter frequency or interference.

Apply A* to reconstruct. Columns with nearer centres cannot reach |x−y|>4D+3. The reconstruction error ‖A*A−I‖ is at most (2+η)η. Hence

    Pr(d > 4D+3) ≤ [(2+η)η + 4n M³ε]².

Multiply that bound by 2n+1 and add 4D+3 to bound the mean, since the two marks each move at most one link per write. The interval checks use 220 decimal digits with outward enclosures, followed by rational arithmetic.

| D | ε | Through write | Beyond | Probability below | Mean d below | Absolute net mean work below |
|---:|---:|---:|---:|---:|---:|---:|
| 80 | 10⁻¹⁶ | 10⁷ | 323 | 1.8 × 10⁻¹⁷ | 323.000001 | 12.087 |
| 196 | 10⁻³³ | 10²⁰ | 787 | 1.7 × 10⁻²⁵ | 787.000033 | 24.976 |

## Why the bound extends to arbitrary ages

Here D may vary. This argument gives an asymptotic bound without using the finite table as an extrapolation.

1. For fixed b=±1/36, the [irrationality measure of π below 8](https://doi.org/10.2140/moscow.2020.9.407) gives dist(jb,πℤ) ≥ c₀ |j|⁻⁷ for j≠0 and some c₀>0. Indeed compare π with j/(±36k) for the nearest multiple kπ. Thus the phase-chord loss on overlapping translates grows at most polynomially in D.
2. Let Tⱼ carry (Rⱼ,Rⱼ₋₁) to (Rⱼ₊₁,Rⱼ) by the recurrence. Replace bj by bj+θ and form the product Tₘ…T₁. Its first entry is a trigonometric polynomial of degree m whose leading coefficient has magnitude s⁻ᵐ, from taking the sine in every factor. Its root mean square is at least s⁻ᵐ.
3. Some shift θ=hb with 0≤h=O(m⁷) gives magnitude ≥s⁻ᵐ/2. To see this, approximate b/(2π) by reduced p/q with q≤Q and |qb/(2π)−p|≤1/Q by pigeonholing, Q a sufficiently large constant times m⁷ rounded up. Step 1 forces q>2m. The q grid values at 2πhp/q reproduce the exact root mean square by discrete orthogonality. Moving each to hb changes the value by at most 2πm√(2m+1)/Q times that root mean square by Cauchy–Schwarz on the coefficients.
4. The shifted product equals Bₕ₊ₘ Bₕ⁻¹ for Bⱼ=Tⱼ…T₁ at zero shift. Determinant one gives ‖B⁻¹‖=‖B‖. Thus some D≤h+m has ‖B[D]‖≥s⁻ᵐᐟ²/√2. Choose the most contracted unit input (R₁,R₀). Then |R[D]| and |R[D+1]| are at most √2 sᵐᐟ². Truncate after D and reflect as before. There can now be defects at ±D as well as ±(D+1), all O(sᵐᐟ²) since only the two small values enter. The truncated vector has norm at least one before normalization. The column and operator errors therefore decay exponentially in m. Polynomial overlap and phase losses preserve exponential decay.
5. Take m a sufficiently large multiple of log(2+n) rounded up. The same pair argument makes the tail probability less than (2+n)⁻³ for all large n, with cutoff O(log⁷(2+n)). Any prescribed inverse power is possible by increasing that multiple. The mean and signed switch bound follow.

For an **isolated single on an infinite line** these same columns give a uniform-in-time bound. Compare the approximate i columns at successive m. Their overlaps with every other phase of the preceding family are exponentially small by the same gap argument, since only polynomially many translates overlap. The near-identity VV* implies that after aligning phases the two i columns differ exponentially little in norm. Their support sizes grow polynomially, so the differences are summable even in ℓ¹ with any polynomial position weight. Both translated families converge in operator norm by convolution to a unitary diagonalization with localized columns. Thus for a sharp start the amplitude at any distance is bounded at every write by a sum of two autocorrelations of the absolute limiting columns, with every position moment finite. Repeated pair contacts prevent using that last argument for the pair itself.

**A spreading control.** Release a single neutral upper U against vacancies on the same alternating line. The electric slope vanishes. Fourier transformation of the two-component step now gives eigenvalues exp(±iω) with cos ω=s cos k, s=1/√2. For a sharp launch the mean squared displacement divided by n² tends to the pitch average of (dω/dk)². Indeed in the Fourier derivative the two leading terms lie on orthogonal branches and the derivatives of the smooth projections remain bounded. Averaging 1−(1−s²)/(1−s² cos²k) gives 1−1/√2. The [integer check](test_work_cycle.py) gives .292908… at 100 writes. This distinguishes localization from simply using an alternating order.

**Scope.** A supplied cut singles out two stocks and fixes the boundary charges. More live ranks would add discrepancies away from the measured pair contact. The theorem gives a bound on a two-stock comparison with the same rule. It gives neither an age-independent pair radius, a lower spectral gap for dissociation, nor retention of the [three tags](tagged_repeat.md) on the full releases. It supplies no baryon identification or absolute rest energy for OW-13–15 and does not extend [OW-04](../row_04/SCOPE.md) to other contact orders.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.work_cycle"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_cycle"
~~~
