# H measures three field weights at one write

**The two electric ports at H resolve a changing distribution of charge transfers on fixed field faces.** Independent signed pulses determine the field step in calibrated apparatus units. Converting the field measurements into lengths with one common changing scale still misses one of the two independent entropy responses. Using the transfer frequencies instead allows both local entropy changes to be read, at a sharp cost in agreement with the other side.

[Readings](face_scale.json) · [Calculation](face_scale.py) · [Checks](test_face_scale.py) · [Two drives at each end](../row_26/two_units.md) · [Common reading criterion](../row_26/common_area.md)

## 2a · Charge and pilot calibration

Use the [four-holder transfer](../row_26/outside_words.md) on Level 202, radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The registration comes from the [fork](fork_light.md) and [additional ports](aperture_clock.md). The measurements are simulated follow-ups. Transfer the GHI triple in its original places on fresh copies with V vacant and the specified fixed exterior. Count three unobserved repetitions of IG, GH, HV including waits. At nine, stop and hold the charges. Use the [sharp handoff](joined_light.md) with zero initial magnetic difference. H (1549354375) compares its electric readings on ports 0 towards G and 8 towards V at handoff and one continuing field write later. Keep every outcome.

Call the three faces at H **C, U, F** at ports 0, 8, 2. Write \(c,u,f=h^2/A_i\) respectively. With E measured in charge thirds, the [registered field step](../../../reciprocal_seam/SPEC.md#electric-seams) changes E by \(-J\operatorname{diag}(h^2/A_i)J^T E\) for zero initial magnetic difference and incidence J. The two port rows are C−F and U−C. IG and GH are both F−C, HV is U−C. Each path edge from the final vacancy towards V has changed by −1. Subtract the V branch at the respective writes, then subtract initial from final.

| Vacancy | Initial H0, H8 | H0 increment | H8 increment |
|---|---|---|---|
| V | 0, 0 | 0 | 0 |
| H | 0, −1 | −c = −1/9 | u+c = 1/6 |
| G | 1, −1 | −2c−f = −11/48 | u+2c = 5/18 |
| I | 1, −1 | −3c−2f = −25/72 | u+3c = 7/18 |

The initial steps set each port’s gain. Use stable positive gains between the two writes, with arbitrary common offsets for each port and write. Among the two branches with identical initial readings, I has the larger final H8. This identifies the bins locally given positive weights and resolved sharp readings. H gives c and u. G's H0 gives f. Use G’s H8 shift as a check. After sorting, both I increments must equal twice G’s increments minus H’s.

On separate held copies displace the face flux by plus or minus one calibrated incidence row at H. Divide the signed electric difference at one by two. The resulting matrix, with output rows and launch columns ordered 0, 8, is
\[
 \frac1h\begin{pmatrix}c+f&-c\\-c&c+u\end{pmatrix}
 =\frac1{48}\begin{pmatrix}17&-16\\-16&24\end{pmatrix}.
\]
This subtraction also works on the original nine with all matter held, since the difference is independent of the initial electric reading. Matching the field chart and pulse units across the two preparations is required. One off-diagonal reading gives h by division, then each weight follows. The result is \(h=1/3,\ A_C=1,\ A_U=2,\ A_F=16\). Doubling h and quadrupling the weights as a detector control preserves every charge increment but halves these pilot readings. Without independent calibration of the magnetic pulse strength relative to the electric unit that distinction can disappear. An absolute error of \(10^{-5}\) per **normalized** increment and pilot entry, after resolving the bins, costs less than .013% in h and .5% in each face weight. These are required tolerances. They do not bound the error of any conversion to a physical area.

## 2b · What happens to a proposed area?

The chart gives exactly these three incident faces at GHI. At BFA every corner belongs to F alone. Its two local sides cancel in each incident electric row, so BFA itself cannot repeat H's transverse measurement. Every one of the above coefficients is fixed for all colour preparations. This follows from the field rule on each sharp branch, even if the branch probabilities change.

Allow both ends to use arbitrary differentiable functions of the recovered weights, station labels, fixed calibration data and one common scalar conversion that may vary with the drive. This includes using independent area and volume formulas per end. At their common reference the two corrected slopes \(\eta(dA-H_0 dV)\), with rim corrections \(H_0\) fixed separately, have rank at most one. On the G binary and B binary drives the [required matrix](../row_26/two_units.md) is \((\ln 2/6000)I_2\), of rank two. Even approximating each entry costs at least \(\ln 2/12000\) nats in maximum error, by strict diagonal dominance. A varying independent lapse at each end, or a measured volume supplied separately, is additional information. The field step counts a declared operation. The inference gives no proper seconds, physical boundary coverage or three-volume.

## Could the abundance of the four answers repair agreement?

For a frequency control uniformly permute the three slots before transfer as in [two doors](../row_26/two_doors.md). G's binary and ternary preparations change the probability of the G bin by +.0000172491 and −.0000694177. The two B controls give zero. **No such order averaging is needed for the following bound.**

Consider any one-copy inside score using only the stopped charge and its subsequent field and clock transcript. All later readings then depend on the input only through the vacancy. Allow fixed processing, independent randomization, repeated pulses and adaptive stopping. Exclude access to earlier colours or histories, and any other preparation-dependent field, clock rate or gain. The six original exterior observers may make any separate measurement, without access to the transferred signal, hidden label or shared auxiliary. This is the independent-agreement test of [common area](../row_26/common_area.md). A signal sent across the cut could let both sides copy the same answer and belongs to a different test.

Let \(P_{vj}\) be the probabilities of vacancies v given the sector answer j on the opposite side at the blank. The uniform triple is conditionally uniform within each sector. Write \(b_v\) for the mean inside score for v. Subtract \(b_G\). Only one vacancy route reaches I, through transfers at visits 3, 5 and 7. The intervening turns on occupied pairs are unitary, so I has the same probability in all three columns. To pass the two conditional differences set
\[
 M_{jv}=P_{vj}-P_{v,\mathrm{alt}},\quad
 j=\mathrm{sym,mixed},\ v=H,V,\qquad
 M\binom{b_H-b_G}{b_V-b_G}=
 \binom{\ln2+3\ln3/10}{(\ln2)/2+3\ln3/8}.
\]
The solution is \((-121.6730,128.3752)\) nats.

**A majority survives every exterior response.** The [interval calculation](test_face_scale.py) expands G's vacancy effect with the [permutation amplitudes](../row_26/outside_words.py) of the nine visits. On the symmetric and alternating sectors its probabilities exceed .61. On the mixed sector the scalar part is .5309816 and the remaining terms have norm below .016 by summing absolute coefficients of the swaps and imaginary cycle. Thus every conditional input, even after an arbitrary exterior result, gives G probability above one half.

By convexity replacing a randomized inside score by \(b_v\) can only lower mean absolute disagreement. For each exterior result the best prediction of this score is its median \(b_G\). At the blank this costs at least
\[
 P_H |b_H-b_G|+P_V |b_V-b_G|=38.68869\ldots\ \text{nats}.
\]
Equality is attained by setting \(b_I=b_G\) and predicting a constant outside, when only the inside conditional means are required. Errors of at most .01 nats per conditional difference still cost more than 38.15 nats, from the weighted absolute row sums of \(M^{-1}\). This restricts shared one-copy scores. It allows accurate recovery of means over many copies and makes no exclusion of an independent physical survey.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.face_scale` from the repository root to reproduce the receipt.
