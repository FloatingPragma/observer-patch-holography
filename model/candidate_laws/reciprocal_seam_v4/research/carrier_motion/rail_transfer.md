# Can the surface counters predict the next report?

**2a · The withheld question.** Launch one positive charge at G with two coherent colour tags. Give only the second tag a quarter turn at J on visit three. Read both quadratures at visit seven. Two panels use measurements at visits 7, 8 and 9 on other preparations to predict the withheld comparison. Each predicts the computed signs within \(5\,10^{-10}\). Reversing the quarter turn misses by more than .51.

**2b · Shared prediction.** P and Q each reconstruct a coherent return from their own signs and then agree on the probabilities of every sequence of diagonal filters from a sharp launch, up to the propagated error. They recover a step in [.09119, .09203] on the chosen G modular clock without input gate frequencies. See [how these readings give positions and velocities](rail_space.md).

[Raw expectations](rail_interference.json) · [Inference](rail_transfer.py) · [Results](rail_transfer.json) · [Controls](test_rail_transfer.py) · [Algebraic identities](RailTransfer.lean) · [Spacetime proof, N.290–292](../../../../../paper/tex_fragments/OBSERVER_SURFACE_DYNAMICS.tex)

## Whose readings?

Use the [eleven named homes and two receiver teams](rail_motion.md). G is 1597177767. P reads 1597177765 towards 1597177786 and Q reads 1597177412 towards 1597177456 for the terminal checks. Each has its assigned link ends for the [angular sign readings](rail_modes.md). Keep the exterior fixed at G, zero initial internal differences, ten vacancies and the same repeatable contact order. Both tags undergo the same stationary unitary on the eleven positions. These are prepared, simulated v4 follow-ups on `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202. Manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.

On fresh copies calibrate normalization and the real and imaginary parts of five angular modes on each sharp home. P uses \(E=8\pi/(7u)\), \(u^2=(1+1/\sqrt5)/2\), \(u>0\). Q uses \(.97E\). A terminal colour sign and an angular sign are scored on the same stopped copy. Invert the calibration on the averages of these products. This recovers signed means for each home without receiving an individual placement record. The procedure supplies angular weights, phase settings, repeatable launches, coherent colour reversals and matched stops. It measures no free light speed.

## The inverse in three stops

Let \(a,b,c\) denote the unobserved amplitudes at the three stops. Their squared magnitudes come from ordinary angular means. All components are nonzero. The following identities show why observationally equivalent descriptions make the same predictions.

1. On separate copies at visit seven reverse the second colour at one home \(i\). Score the two terminal colour quadratures at eight. The signed complex result for home \(j\) is \(Z_{ji}=\overline b_j(b_j-2U_{ji}a_i)\). Then \(K_{ji}=(|b_j|^2-Z_{ji})/2\). Ten reversals suffice since \(\sum_i K_{ji}=|b_j|^2\). Divide by \(|b_j a_i|\) to obtain \(V=D_b^*UD_a\), with \(D\) denoting the diagonal of component phases.
2. On fresh copies reverse only the second colour at B, J and L together at eight, a diagonal sign \(S\). The last report gives \(p=|c|^2\) and \(k_j=\overline c_j(USb)_j\). The linear system
\[
 (\operatorname{diag}(p)VS-\operatorname{diag}(k)V)z=0
\]
   has the solution \(z=D_a^*b\). The scaled second smallest singular value exceeds .0758 after errors. Thus a unit solution fixes \(\operatorname{diag}(z/|z|)V\) up to one scalar phase. A mask missing any of the three first disjoint pairs cannot give a unique kernel by this test. The proof gives the two independent rescalings.
3. The result is \(U\) up to a scalar and a fixed diagonal basis change. Both disappear from the probabilities of all monitored words and unmonitored endpoints. The two adjacent sets of sharp effects also generate the entire placement matrix algebra. Inserting a later effect between two earlier projectors yields a matrix unit times a nonzero coefficient when their columns share a nonzero row. Ten certified links connect all eleven homes. This statement concerns observable combinations. Arbitrary physical interventions require their own implementation.

## Uncertainty and independent comparisons

* The input sign expectations are **calculated**, rounded at \(10^{-11}\) with an arithmetic allowance giving \(2\,10^{-11}\) per entry. This precision is a condition on the instrument. The proof propagates it through the calibration, polar projection and kernel, bounding the operator error by .000052 for P and .000058 for Q. At length \(n\) a conservative probability error is \(2n\eta\) with \(\eta\) the operator bound. No such shot precision has been demonstrated.
* Diagonalize the inferred return. The [clock convention](rail_clock.md) uses the reference obtained by averaging the G launch over returns. Choose the largest product of weights among positive phase differences below \(\pi/10\). Both panels select ranks 1 and 8. Divide the selected phase by the log weight ratio. This rate concerns that pair. A [separate terminal experiment](rail_elapsed.md) tests the gaps between four marks.
* Compare the independent clock counts and monitored releases. Across 11,264 frequencies per panel at 1,034 lags, the maximum central discrepancy is below .000163. The longest comparisons have allowances as large as .120. The maximum word discrepancy is below .000175 for all 72 monitored words. The added joint sampling risk is .001.

## Does a single home give the optical clock?

At each candidate home on the G launch, compare visits 3, 5, 7 and 9 without reading the intermediate placement. On a pair \(i<j\), reverse the second colour at \(i\) and the first at \(j\) on occupation of that home. With complex terminal mean \(Z_{ji}\) and the single-reversal means \(s_i,s_j\), the ordered comparison is \(K_{ji}=(Z_{ji}+1-s_i-s_j)/4\).

A pointlike weight-one current on an increasing optical line requires \(d_{ij}=|K_{ji}|^{-1/2}\) to satisfy \(d_{02}d_{13}=d_{01}d_{23}+d_{03}d_{12}\), and \(-K_{10}K_{21}\overline{K_{20}}\) to be positive real. Independent nonzero complex gains at the four marks cancel in these tests. The [signed trials](rail_pair_signs.json) simulate \(2^{34}\) binary outcomes per setting in aggregate. All 132 complex readings agree with the central predictions to .0000077. With simultaneous correlation error .00003466 and sampling risk .0005, all eleven homes fail both current tests. The smallest gap after division by \(d_{01}d_{23}\) exceeds .096. The smallest phase miss exceeds 1.10 radians.

This excludes this particular local optical reading on the stated preparation. [Extended colour paths](rail_lag.json) provide a different detector on a different preparation. The open comparison is the [same optical channel on the dated G marks](rail_circle.md), with an [affine calibration](rail_branch.md) to select expansion. A reset between marks would test a different correlation.

[Pair reader](rail_pairs.py) · [Gaps by home](rail_pairs.json) · [Pair controls](test_rail_pairs.py)

## Replay

From the root of this repository, run with the project Python environment.

```sh
module=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
for reader in rail_transfer rail_pairs rail_space
do
    python -B -m "$module.$reader" | cmp - "model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/$reader.json"
done
```
