# One return question dates the eleven-site release

[Recover the clock without a supplied spectrum](rail_transfer.md) · [Measure gaps between marks](rail_elapsed.md)

[Four-date optical prediction](rail_circle.md) · [Change of reference](rail_reference.md) · [Repeated returns](rail_expansion.md)

**2a · Local observation.** P and Q each use one binary terminal question on separate clock copies. The signed field bin at write three is zero exactly for a return to the launch tag G. Each receiver recovers all eleven weights of the cycle average and a modular gap from its own counts. The clock uses the calibrated signed spectrum and no placement histogram.

**2b · Shared dates.** Each team orders its eleven private records. They agree on a duration between .090714 and .092503 modular units per return on the specified pair of modes. The common last date lies between .91474 and .91747 after release. A faster measured phase confirms the dates and excludes this modular rate on the whole algebra.

[Independent clock counts](rail_lags.json) · [Detector calibration](rail_signals.json) · [Clock receipt](rail_clock.json) · [Inference](rail_clock.py) · [Independent tests](test_rail_clock.py) · [Material comparison](rail_motion.py)

## What a receiver needs

The guide is from `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups on those enrolled contacts. Keep the seven-site XABCDEY guide and add neighbours 1597177432, 1597177787, 1597177738 and 1597177414 at A, B, D and E. In the eleven-site material vocabulary the launch at 1597177767 is G, the X of the [seven-site clock](seven_clock.md). The registered return changes when the four neighbours participate. No seven-site duration is transferred.

Supply one charge at G, ten vacancies, zero initial internal flux and the fixed outward unit at G. Repeat the registered contact order. P reads seam 1597177765–1597177786 and Q seam 1597177412–1597177456. Each panel's third-write zero is unique to G. The Collider clock generator samples this binary marginal independently of the position trials. The field transfer and zero-bin identification are calibrated separately.

For each private stop take fresh copies, wait another \(k=0,\ldots,1023\) complete returns without marking a placement, then perform the terminal field comparison. Each delay uses \(2^{27}\) independent trials. No new samples are drawn by the inference. Each team receives private names for its count rows, its own launch name and the acquisition window of eleven successive complete returns. The replay removes row order and hashes each local count list to make its alias. It opens the source order only to check the result. There is no global date. The launch at each team fixes that team's origin.

## Recovering the reference and phase

Write \(U\) for the signed return, with distinct unit multipliers \(z_i\). The cycle average of the sharp launch has weights \(w_i\) by geometric summation. At an unknown stop \(n\), the yes probability at lag \(k\) is
\[
 p_n(k)=\left|\sum_i w_i z_i^{n+k}\right|^2.
\]
All 110 ordered ratios \(r_{ij}=z_j/z_i\) and the constant are separated by chord distance above .000874. For \(V_{rk}=r^k\) on lags 0 through 1022, a column of \(V^*(VV^*)^{-1}\) applied to the yes frequencies estimates \(C_{ij}(n)=w_iw_jr_{ij}^n\). The 192-bit check constructs the Gram matrix by geometric sums and multiplies the resulting filters by the explicit exponentials. Maximum residual is below \(3\,10^{-43}\). The same projection of translated detector effects isolates a nonzero multiple of the matrix unit. Its adjoint and products generate the corresponding corner.

The filter design uses eigenvalues. Only the independent test uses eigenvectors. Start in increasing principal eigenphase order with the ten lines from mode five and the line joining six to nine. Write \(A_{ij}=|C_{ij}(0)|\). The ten products identify the other weights in order. For anchor \(a\) and partners \(b,c\),
\[
 w_a=\sqrt{A_{ab}A_{ac}/A_{bc}},\qquad w_j=A_{aj}/w_a .
\]
The intervals put the eleven principal labels in decreasing weight order 5, 9, 7, 8, 2, 11, 1, 6, 3, 10, 4 at both panels.

Use decreasing weight ranks henceforth. Require the Heisenberg phase \(\arg r_{ij}\) for \(i<j\) to be positive and to remain below a half-turn through all ten increments. Three pairs qualify, (1,8), (3,4), (9,11). Select the largest measured coefficient within this class. It is (1,8) at both receivers. This clock convention matters. Other choices of reference, line or phase lift can give other durations.

The measured gap is \(g=\log(A_{12}/A_{82})\), since the common factor \(w_2\) cancels. The modular action on the 1,8 matrix unit turns by \(tg\). Divide the measured phase of \(C_{18}(n)/C_{18}(0)\) by the gap to recover the date without the stop number. Shift the launch filter one lag, using indices 1 through 1023, to measure the increment. The shifted and unshifted filters share trials. The local intervals in `panels.P.times` and `panels.Q.times` are sorted by their endpoints. Corresponding intersections give `consensus`. The last date divided by ten would also constrain the common increment if the equally spaced window is used.

| Quantity | P | Q |
| --- | ---: | ---: |
| Measured gap | 2.29793–2.30069 | 2.29797–2.30074 |
| One return in modular units | .090714–.092508 | .090709–.092503 |
| Largest rapid phase chord error | .001034 | .000648 |
| Nearest wrong rapid phase | > .24758 | > .24758 |

## Tests that can fail

**A withheld phase.** Reserve the relative phase on the faster 1,2 line. Only its launch magnitude enters the gap. Multiply the measured 1,8 angle by the ratio of calibrated frequencies \(\arg r_{12}/\arg r_{18}\). The fast line exceeds one whole turn within the acquisition window. Every predicted point agrees on the circle within .00104, against allowance .00819. Every wrong date misses by more than .2475. The separate triangle relation \(r_{18}r_{82}=r_{12}\) gives maximum closure error below .000381. The tests reuse lag counts.

**A failed extension.** The other log gap \(\log(A_{18}/A_{82})\) would give a 1,2 angle below .038 at the measured clock increment. Shifting that filter by one lag gives an angle above .861 at each receiver. Thus the cycle average on this preparation cannot implement the full return at the selected modular time.

**A retained alternative.** All G return probabilities are invariant under complex conjugation of the dynamics. The signed gate law supplies orientation. A proposed +i phase on G after one return would give a return to G at two with probability .56224 versus .06277 under conjugation. The [independent calculation](test_rail_clock.py) checks this forecast. These were not additional trials.

**What the times mean.** The counts refer to unmonitored, repeatable copies and to the registered complete return. Transfer to the position samples or marked paths requires matched triggers. Neither the duration of a single field write nor a conversion to proper seconds follows. No clock reading specifies a particular intervening history.

## Uncertainty and replay

For each complex filter \(b\), bound the score error by
\[
 .00033\|b\|_2+10^{-9}\|b\|_1 < .00001220 .
\]
The second term covers probability rounding. The tests compare all 1034 probabilities used by the Collider with interval spectral propagation. Applying the bounded-sum inequality to the real and imaginary scores and taking a union over two panels, twelve windows and eleven filters gives failure at most \(4\cdot264\exp(-2^{27}(.00033)^2)<.000475\). Dependence between the filters does not affect that union bound. For a complex reading of modulus \(m\) and error \(e\), its phase radius is \(\arcsin(e/m)\). Add the radii at stop and launch. Carry the launch magnitude intervals through the log ratio and divide the positive phase interval by the positive gap interval. This covers sampling with the supplied signed law, calibration and sharp preparation.

From the research repository run

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m "$m.rail_clock" | cmp - "$k/rail_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_rail_clock.py"
~~~

## Conditional sequence prediction

The eleven weight intervals also give \(m_j=\sum_i w_i z_i^j\). If the apparatus can make repeatable binary projections onto G while preserving all coherence on a miss, these numbers determine the probabilities of every finite adaptive tree of such tests. In each branch replace misses by \(I-P\), where \(P=|G\rangle\langle G|\). Expand and use \(PU^jP=m_j P\) between retained projections. A branch ending in a hit gives a scalar amplitude. A branch ending in a miss has its parent's probability less that of the hit. This is invariant under simultaneous conjugation of every multiplier.

The [interval test](test_rail_clock.py) propagates each team's inferred weights through two further predictions. At five the return probability lies in [.07076, .07219] on an unmarked release. Ask the binary question at two and discard the result. The probability changes to \(|m_2m_3|^2+|m_5-m_2m_3|^2\), in [.26121, .26766]. Direct multiplication of the independent exchange gates verifies both intervals. The intervening instrument is a proposed comparison. An exact placement record on a miss or a destructive terminal field read would have a different operation.
