# Which part of the neutral charge profile survives a clock change?

**On the repeatedly tested three triples, every site in the middle has positive mean charge and every site in the ends has negative mean charge.** This holds throughout the two measured timing conventions and between them, including unequal contacts with the receiving station. The claim concerns the lowest line with the return flux set by the station's idle electric cost. That is an observable choice of preparation. It followed a winding control which can reverse the answer.

[Initial question](DESIGN.md) · [Revised question](FOLLOWUP.md) · [Ten-owner experiment](../return_threshold/README.md) · [Integer contractions and filters](measure.py) · [Readings](readings.json) · [Inequalities in Lean](Balance.lean)

## Three readings from a uniform launch

Use the [enrolled comparison](../return_threshold/PROOF.md) on the Level 202 radius 7,904 aperture, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Holders 0–8 in the order in the receipt form the target. The return station 1557806850 closes the ring. The measured price of its two bordering electric links in squared thirds is b²+(b+3p)². The target charge p in units of e is 0 for N or 1 for P. The cheapest initial return has b=0 for N and either −1 or −2 for P. Specify both possible pickup paths before measuring a release.

[Counting weak members](../return_threshold/blocks.json) on separate copies selects three consecutive triples without opening their signs. Check the alternating three-member exchanges, colour singlet, station and flux throughout the dwell. The exceptional weak member is the upper for N and the lower for P. Its location among the three triples gives three coherent alternatives. Write w for the probabilities of those locations. The mean triple charges are w−1/3 for N and 2/3−w for P. Each site receives one third of its group mean. The two cyclic launches give w=(1,1,1)/3. N begins with three zero means.

Take a as the clock ratio multiplying all ten squared electric readings divided by 18 per unit of exchange action. Let L and R be the exposed fractions at the left and right end. In units of 18 times the exchange generator the projected comparison is

    K = [125 −1   0]
        [−1  126 −1] + diag[L(6,9,9) + R(9,9,6) + a(A+2bB+10b²)].
        [ 0  −1 125]
    N   A=(27,18,27), B=(9,0,−9)
    P   A=(28,37,82), B=(6,15,24).

To reproduce the reduction, form the three integer columns F with norm 36 from the alternating sums and two colour determinants. The code acts on all 3,888 nonzero words in each sector with all eight interior dressed exchanges. It contracts the result with Fᵀ/1296, and separately counts both edge mismatches, each signed electric seam and its square. Edge mismatches leave the retained subspace. Each contributes half its weight to the projected generator. The receipt verifies the signed **site** averages separately. Following the registered pickup and its reflection through every word gives matrix elements 2/9 between opposite ends, zero elsewhere, and verifies the reverse returns. These reductions use the commissioned exposures and the registered electric rule. They are simulated expectation readings.

## Why the signs are forced

For N at b=0 subtract the middle diagonal. The two remaining diagonal prices are d=9a−1−3L and e=9a−1−3R. The lowest vector is proportional to (u,1,v) with positive entries. Taking absolute values can only decrease the energy, and the eigenvector equations on this connected chain exclude a zero in a nonnegative lowest vector. The negative eigenvalue −r obeys

    r=u+v,   u(d+r)=v(e+r)=1.

For 1/2 ≤ a ≤ 1 and 0 ≤ L,R ≤ 1, both prices are at least 1/2 and differ by at most 3. Consequently u ≤ v+3uv. If u ≥ .705, then v > .22 and u(.5+u+v) > 1, impossible. Likewise v < .705. Thus the middle probability 1/(1+u²+v²) exceeds 1/2 and either outside probability is below .705²/(1+.705²) < 1/3. The middle has more than +1/6 e. Both ends are negative. See the ratio and sign lemmas in [Balance.lean](Balance.lean).

For symmetric contacts t, the middle to outer amplitude ratio y satisfies y²=(9a−1−3t)y+2. The middle charge is positive precisely for 3a > t. Without electric exposure at stopped contacts it vanishes. At a=1/4 and both contacts fully exposed the sign reverses. **Keeping the timing fixed and changing only the winding selection can also reverse it.** At a=1 and L=R=1 the minimum over all b has a middle charge of −.327495 e, against +.601861 e at the idle return. Checking b=0,±1 suffices for N because each diagonal increases beyond ±1 on its respective side. At a=1/2 with stopped edges the unconstrained minimum also has negative middle charge.

## What the positive work difference proves

Choose the end of lower price D=min(d,e). At b=−1 the P diagonal differs from N by a(−1,−1,17), at −2 by its reflection. Use the orientation that lowers the chosen end. Restrict the trial to this end and the middle. In the same units its energy relative to the N middle is −a−s with s(D+s)=1. Since r(D+r) ≤ 2 and D+2s ≥ 2, increasing s by .42 gives a product greater than 2. Therefore

    E_N − min(E_P) ≥ (a+s−r)/18 > .08/18.

Each orientation has a nonzero pickup by positivity. A single fixed direction need not release energy. For a=.5, L=1 and R=0 the two releases are +.022292 and −.003685. The result concerns a **closed reaction**, including the changed station. Let A denote a proposed N minus P target price and Bᵢ the lower minus upper reference price at station i, allocating all returns consistently. Two readings A−B₁ and A−B₂ and the cross-check B₁−B₂ have rank two. A shift of all three prices by the same amount leaves every reading unchanged, including the reverse reactions. A common energy per unit charge gives such a shift. The local electric and exchange meter fixes its assigned part. Identifying free rest masses needs an independent charged reference or a separate inertial comparison and the connection to these supported groups.

## Can a finite observer select the line?

Use a separate spectrum measurement and a matched phase reference. At the three measured energies E₀ < E₁ < E₂, compare idle with delay τⱼ=π/(Eⱼ−E₀) for j=1,2. Retain the bright output of each comparison, with response

    (I + exp(iE₀τⱼ) exp(−iHτⱼ))/2.

These two factors pass the lowest amplitude and remove both others. They require no charge sign. At a=1 and stopped edges the delays are 6.860504 and 6.664324 for N, 6.827044 and 2.158408 for P. The cyclic sources pass at 25% and 27.9078%. The selected N middle reads +.638071 e. After one action without the filter it reads −.009089 e. A [direct 512-comparison replay](../return_threshold/blocks.json) tests finite holding on the prepared line. The following conservative bound also covers line selection.

* Write Π for the retained subspace. The maximum absolute row sum of the Gram matrix of (I−Π)HΠ at all eight timing corners and three station sectors is 1655/972. The integer residual in the code includes both exterior exits, orthogonal to the interior by the station and to each other by the flux on bond 9. Each boundary swap is injective. Their Gram contributions are diagonal, L²(6,9,9)/36 and R²(9,9,6)/36. The squared operator norm is convex in the three settings, hence below 2 throughout.
* Over a time step h, the discarded amplitude is bounded by h times that leakage norm before squaring. Integrating its return to Π gives an error at most h² in the retained amplitude. Summing over contractions gives at most τ²/n for n equal checks in duration τ. The excited eigenvalues relative to the middle in K are at least .5 by interlacing with the two ends, also for P. Thus τⱼ ≤ 36π. With n at least 10¹² times each duration, the two half-weighted delays together cost at most 36π/10¹² in operator norm. Grant another 10⁻⁹ total operator error per two-delay filter for phase and timing. These are sufficient precision assumptions, not achieved laboratory tolerances.
* Both lowest vectors have middle amplitude at least 1/√2 since the sum of squared side ratios is at most their sum divided by that sum. For P, either outer ratio is at most the positive solution of x(.5+x)=1, below .781, and one is at most 1/9.5. For N both are below .705. The cyclic overlap therefore exceeds .12 by projecting onto the middle launch phase. For filter error ε ≤ 36π/10¹²+10⁻⁹ the conditional probability changes by at most 4ε/.12, smaller than the outer sign margin.
* Each opposed pickup amplitude exceeds 1/900 in total. Indeed one P side and both N sides have diagonal gap at most 8, lowering at most √2 and amplitude ratio above .1. Multiply by the middle normalizations and 2/9. Between filtered cyclic endpoints each ideal early or late amplitude thus exceeds .12²/900 in modulus. The phase difference error over one action is at most 2 asin((2ε+10⁻¹²)/(.12²/900)) < .08/18. The ideal release on the cheaper channel is at most a/18 since the diagonal drops by at most a. No wrapping is needed. This bound assumes coherent comparison of the two paths and exact projected pickup. It controls the systematic approximation, with shot statistics separate.

## Replay

From the research repository root with NumPy and SciPy run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.triple_balance
d=model/candidate_laws/reciprocal_seam/openwave/row_14/triple_balance
python3 -B -m "$m.measure" | diff - "$d/readings.json"
python3 -B -m unittest -v "$m.test_balance"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Balance.lean")
~~~
