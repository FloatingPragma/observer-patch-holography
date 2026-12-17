# Can an electric pulse measure a third material component?

**2a · Measurements and fields.** Use a clock filter fitted only to the cold circuit pulses at 0–3. At 153–158 the same times and 22 signed tour responses predict a nonzero arm component perpendicular to the plane of the first two guide arms. Reversing the roles works too. Conversely, the colour survey predicts an individual withheld electrical reading at each contact. Both predictions pass. Forcing a zero normal component fails both.

**2b · What the teams share.** The colour surveys at 152 and 153 and the stopped electrical totals agree on the two signed projections below. The new test uses a binary flag for each mouth. It has no map of spatial positions in the pulse detector. The common quantities are components of the equal-weight material displacements. Neither a propagation speed nor a conversion to proper length follows from this comparison. The third component uses a common frame for nonadjacent arms.

[Calculation](axis_light.py) · [Results](axis_light.json) · [Independent checks](test_axis_light.py) · [Algebra](AxisLight.lean)

## Preparations and readers

Use the settled Level 2 component of 317 holders, 409 links and 94 oriented circuits. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594` and archive SHA-256 `81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb`. The mounted archive and manifest were checked.

These are retrospective comparisons of **simulated follow-ups**, using [colour trits](turn_records.json), [cold pulses](lap_tapes.json.gz) and [stopped surveys](rim_readings.json). They are not additional observations in the archived history. Each trit uses a returned colour, with the booked exchanges undone. Each cold pulse sends a positive colour round one circuit, returns the stock and compares subsequent electric means to the parked reference. Use the matched local count of continuing field writes after that delivery. Release matching, the free face step, circuit sizes and the trit table are premises. The calibration uses anonymous circuits. To deploy the weights, use the orientation and enrolled steps of each selected tour from its own launch log. A different permutation and a different set of reversals are used at each tap.

## The binary comparison

The six observed mouth directions in the 152 survey have a useful property. Let \(a,b,c\) be the references at 0 facing 3, 16 and 64. Their off-diagonal dots are \(-1/\sqrt5\). Four directions are \(\pm a,\pm c\). The other two are \(b\) and a unit direction with dots \((1,-1,1)/\sqrt5\) against \((a,b,c)\). In particular the last two have mutual dot \(-1/\sqrt5\). The third component follows from normalization in the calibrated Gram matrix. Orient the unit normal \(n\) to the \(a,c\) plane toward \(b\). The last two have the same height
\[
 H=n\cdot b=\sqrt{(5-\sqrt5)/10}.
\]

The pulse test at 152 uses only the trits against \(a,c\) after the four-dot calibration. Set \(m=1\) if both absolute dots are below \(3/4\), otherwise zero. Exactly 179 of 818 ends are marked. The independent three-trit survey at 153 verifies \(n\cdot u=H m\) for every mouth \(u\) in its own frame. The [earlier simultaneous 99% bound](turn_survey.py) for the available colour data is inherited, conditional on the angular calibration and independent trials.

Orient each link in increasing address order. Write \(\sigma_e=m_{\rm tail}-m_{\rm head}\). Then the raw half-difference of its mouth directions has normal component \(H\sigma_e/2\). Just 25 links have unequal flags. For each tour sum \(\sigma_e\) with the signs of the actual electric shifts. The tour scores \(C^\mathsf T\sigma\) take values \(0,\pm1\), with 22 nonzero. The scores can be obtained during enrolment. They contain no range, transit speed or computed displacement. Both receiving links have raw normal component zero.

## Why the filter transfers

Let \(C\) be the signed electric changes of the cold tours, \(G_{ii}=2/(3k_i)\) for circuit size \(k_i\), \(K=CGC^\mathsf T\). At contact \(e\), the row of measured electric means is
\[
 y_t=e^\mathsf T f_t(K)C,\qquad
 f_{-1}=f_0=1,\qquad f_{t+1}=(2-X)f_t-f_{t-1}.
\]
At the 188 centres \(t=1+11j\) up to 2058, form \(Z_t=2y_t-y_{t-1}-y_{t+1}\). Fit times \(a_t\) on one tap only to give \(\sum a_tZ_t=y_0\). Delete one arbitrary column. The omitted equation follows because the exact columns have a single signed dependence, every coefficient nonzero. The error certificate below proves the other 93 columns independent. This needs no private sign key for the training tap.

Write \(J=\sum a_t f_t\). The fitted row says \((KJ(K)-I)e\) is orthogonal to \(\operatorname{im} C\). Since the second differences span rank 93 and \(K\) is invertible on that 93-dimensional subspace, the projected \(f_t(K)e\) span it too. Commuting with those polynomials gives the identity \(KJ(K)=I\) on the entire subspace. On its orthogonal complement the product is zero. Thus the learned inverse transfers to the other tap. No choice of receiver gain or timing is fitted at that other tap.

With \(B\) the matrix of endpoint differences, \(B^\mathsf T C=0\) and \(\operatorname{rank}B+\operatorname{rank}C=316+93=409\). The [material survey](turn_survey.py) removes precisely the orthogonal projection onto circulating link changes. At the other contact the resulting signed arm component therefore equals
\[
 \frac H2\left(\sigma_e-\sum_t a_t y_t G C^\mathsf T\sigma\right).
\]
This is also why flags matter. Changing only a bridge flag difference would leave every closed-tour sum unchanged. The bridge 290–291 itself has material component \(H/2\) in increasing order but zero circuit response. Measuring every pulse cannot recover arbitrary unreported bridge components. One signed endpoint difference supplies that missing comparison on a given bridge.

## Results and controls

| Receiving link | Prediction from the measured pulses | Colour comparison at 153 | Earlier pulse stops |
| --- | ---: | ---: | ---: |
| 153–158 | −.00827198 ± .000164 | −.00827198 | +.37321 |
| 0–3 | −.00673302 ± .000123 | −.00673302 | −.08806 |

Before any field advance both receivers give zero for this signed launch sum because their contacts miss all 22 selected tours. Taking absolute time weights instead gives −.06178 and −.03615. Each [stopped survey](rim_positions.json) agrees with the prediction within \(1.6\,10^{-7}\) at allowances below .000368 per arm plus field error. These stopped comparisons use a different electrical average on the same enrolments. The colour survey supplies the separate material check.

The first two bridge arms \(152\to288\to291\) lie in the \(a,c\) plane and have cross product of length \(1/\sqrt5\). Their determinant with the measured arm has magnitude at least .003626 or .002956 respectively, with field errors included. This result concerns a third material direction in the comparison frame. It does not identify the front of a wave with motion along that arm.

**Reverse test.** In each direction separately, use the independent 153 colour survey and withhold an individual pulse centre at the receiving tap. Choose the greatest absolute time weight at centres at or beyond 94 writes and the greatest absolute tour coefficient, breaking ties by the private index. This retrospective rule selects write 430 in both directions. Remove the selected entry before solving for it. It enters neither the other tap's inverse nor the calibration of material position. The reciprocal fits are two separate leave-one-out calculations.

| Receiver | Private index from zero | Forecast | Measured | Forcing zero material height |
| --- | ---: | ---: | ---: | ---: |
| 153–158 | 1 | +.01239417 ± .00249 | +.01239417 | +.135965 ± .00284 |
| 0–3 | 3 | −.05385300 ± .00195 | −.05385300 | −.154434 ± .00215 |

The tests also propagate the single held circuit directly through the two primitive field shears. A flipped sign at the missing entry fails. Forcing a zero component is a test of the shared material calibration, not an exclusion of every two-dimensional presentation of the underlying process.

## Error budget

The cold pulse error is \(\epsilon=5\,10^{-11}\) per entry, the precision of the previous simulated expectations. The initial unit shifts resolve by rounding. For the 93 retained columns form a proposed left inverse \(R\) rounded to multiples of \(10^{-10}\). In maximum absolute row sum, the exact integer checks give
\[
 \delta=\|RZ-I\|_\infty+4\epsilon\,93\|R\|_\infty<.000045.
\]
The true matrix then has a left inverse of norm at most \(\|R\|_\infty/(1-\delta)\). Correcting the row residual bounds its distance in \(\ell^1\) to an exact \(a\) by
\[
 b=(\|aZ-y_0\|_1+4\epsilon\,93\|a\|_1)\|R\|_\infty/(1-\delta).
\]
The two bounds are .006484 and .004518. With \(g=GC^\mathsf T\sigma\), the change in a weighted sum is at most \(b\max_t|y_tg|+(\|a\|_1+b)\epsilon\|g\|_1\). Include the factor \(H/2\) for the arm.

For the reverse test let \(z_0\) solve the nominal equation for the missing entry in row \(t\), column \(j\). Set that entry to zero in \(y'\). Replace the maximum above by \(\max|y'_t g|+|z_0g_j|\), add the target height error in units \(H/2\), and divide by \(|g_j|(|a_t|-b)\). This absorbs the missing entry's own error without using its measured value. The target colour solution rounded in units \(H/(2\cdot10^{10})\) is checked using its integer divergence residual \(r\). On any edge the error in grid steps is at most \(\|r\|_1/2\). Cut the error potential at any level separating the endpoints. All drops across that cut have the same sign, so the selected drop cannot exceed the total positive residual. This gives material error below \(2.42\,10^{-9}\).

[Lean](AxisLight.lean) checks the commuting transfer step, the zero raw component identity, determinant reduction and held amplitude difference. The numerical rank and error certificates are checked by the reader.

## Replay

From the research repository with the archive mounted, run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.axis_light --mounted
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_axis_light.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/AxisLight.lean")
```

Omit `--mounted` for the retained records alone.
