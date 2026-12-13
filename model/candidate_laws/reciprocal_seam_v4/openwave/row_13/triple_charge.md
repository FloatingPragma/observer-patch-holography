# Can the same detector recover each triple's charge?

**Through count 64 a fixed receiver returns the three charge tags and the stopping count on 60 per million original launches in the simulation.** It tests the charge on the terminal groups themselves. A separate set of challenges limits how often a specified earlier two-fragment signal can feed those answers. Requiring this exact discrimination through count 68 exhausts the available directions for one charge pattern.

[Receipt](triple_charge.json) · [Calculation](triple_charge.py) · [Charge checks](test_triple_charge.py) · [Joint replay](test_veto.py) · [Split comparison](veto_plan.md)

## The regional charge report

Use the [six signed launches](escape.md#one-launch-and-one-release) on the twelve holders from 1557806156 to 1557806862. Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and priorities. These are simulated follow-ups. Both vacancies and the compensating stock can move. The exterior stays fixed and faces are parked. Choose a fresh launch for any of 4,8,…,64 continuing counts, including waits. Withhold the initial label and the stop from the receiver.

At the terminal count order the ten occupied reports along the path. Require the first nine to fit within ten consecutive holders. Group them in threes. Each must contain two colours and a weak member. Require the three colour pairs to be exchange-odd, the [signed comparison](../../research/group_records/records.py) on this colour span. Measure each triple's charge by differencing prefix readings after occupied ranks 3,6,9. The tenth report balances their total. Use the occupied positions to control the cuts coherently, keeping the net charges and removing all copies of addresses and weak positions. A permanent record of the precise boundaries changes this detector.

| Label | First triple | Second | Third | Companion | Minimum retained squared singular value × 10⁶ |
|---|---:|---:|---:|---:|---:|
| N, A | +2 | −1 | −1 | 0 | 76.13 |
| N, B | −1 | +2 | −1 | 0 | 68.97 |
| N, C | −1 | −1 | +2 | 0 | 126.25 |
| P, A | −1 | +2 | +2 | −3 | 94.50 |
| P, B | +2 | −1 | +2 | −3 | 93.14 |
| P, C | +2 | +2 | −1 | −3 | 435.89 |

The charges are in thirds of e. Each label has 30 seat choices and 27 weak placements. The receiver acts separately on its 810 alternatives. It can therefore record the charge label before attempting the final count comparison. The charge values use the declared dictionary. The question is how often they classify the launch after free rearrangement.

## Reject each release from the specified split

The challenged split has vacancies at positions 5 and 6 counted from zero, two neutral groups, a colour determinant on each side and squared cut sum 12. Include all [sixteen possibilities](escape.md#the-price-that-the-observers-can-certify) separately and every integer age 0…64 from that split to the terminal count. An age 1 modulo 4 starts with only the two vacancies comparing. This contributes the common phase exp(−i/9), leaving the same directions as the preceding age. Thus 49 ages supply 784 columns B in each charge report.

For that report, F contains the 96 terminal columns from the six free launches at sixteen stops. Split F into the 16 matching columns C and the 80 columns W with a different launch label. Let P remove the span of B and let Q remove the span of PW. Set Z = QPC. The table gives the least eigenvalue of Z†Z. For p = .000060 take the success map

    R = √p (Z†Z)⁻¹ Z† QP.

This maps each matching column to its count slot with amplitude √p. For exact projections it annihilates B and W. Its norm is √p divided by the least singular value of Z. The six maps on distinct charge reports together have norm below .94. A miss completes the measurement. No clock label enters this operation. It needs calibrated coherent access to the columns, including their electric writes.

The simulation retains singular values above 10⁻⁹ in the two projections. The smallest retained value is 1.58 × 10⁻⁸ and discarded values are below 10⁻¹¹. The stacked residuals on all split columns and on F relative to the target are below 10⁻¹⁰ in Frobenius norm. Rank thresholds alone cannot prove exact null spaces for physical data. The following bound tests the fixed receiver without assuming exact rank.

## A frequency bound for the monitored comparison

Check every sharp launch at each stop. Let q bound its **correct** label and count probability from below. Let w bound the probability of a wrong label or count averaged over the six inputs at each stop. On independent split challenges let h bound the pass rate averaged uniformly over all 65 ages and 16 alternatives, including repeated directions. Count every failure as a miss.

At any chosen stop the correct outputs for different launches are orthogonal. On an arbitrary normalized superposition the norm of the desired output is at least √q before adding wrong outputs. Their combined norm is at most √(6w) by Cauchy–Schwarz. This argument can retain a copy of the measured charge. It promises no coherent recovery of private phases after recording it.

Now monitor for the specified split after every count, stopping on the first positive answer. The difference of free and surviving amplitudes expands over first hits followed by undisturbed propagation. The squared norms of the first-hit inputs sum to at most one. The squared norms of the detector responses on all orthonormal split inputs, summed separately over the ages, total 1040h or less. Thus the probability per original attempt of surviving and returning a compatible label and correct count is at least

    max(0, √q − √(6w) − √(1040h))².

For a superposition, compatible means a label in its input support. For any one sharp input the label must match. At q ≥ .0000599 and w,h ≤ 10⁻⁹ the result exceeds **44 per million**. This uses separate challenges for each possible time and controls even coherent addition of the corresponding split outputs. It does not assign a trajectory to the unmonitored copies.

For a numerical sensitivity check, allow 2 × 10⁻⁹ error per real and imaginary component of the 4,860 by 880 stacked input table [B F]. Keeping the receiver fixed, the output error including the nominal residual is below 10⁻¹⁰ + .94 √(2 × 4860 × 880) × 2 × 10⁻⁹. This suffices for the stated q,w,h, assuming the unchanged equal-phase reduction of repeated challenges. No attained measurement accuracy or rigorous error enclosure of the propagation is assumed.

## How the comparison fails

At 68 counts an exact extension of this test needs 17 distinguishable ages for each label. In the N,A output the 794th singular value of [B W] in descending order exceeds .000178. At most 810−794 = 16 directions survive exact rejection. Seventeen nonzero perfectly labelled successes would require at least seventeen independent directions. At 72 counts the 810th singular value exceeds .000025 for **every** charge report. Even a nonzero exact rejection outcome in a single report is excluded there. An entry error of 2 × 10⁻⁹ as above costs at most √(2 × 810 × 970) times that amount in singular value. These are numerical rank witnesses for the specified exact test. Approximate discrimination, more terminal patterns or other charge groupings are separate questions.

Applied unchanged outside its calibration, the 64-count receiver accepts **over 38 per million** on every free input at 68 and 72, always naming a wrong count. On the sixteen minimum-price split inputs at age 68 the pass rate exceeds 13 per million for every superposition. On the first sixteen neutral determinant splits in lexical word order at squared cut sum 14 with the same vacancies, age 64, it exceeds 12 per million. The [other gaps](intact.md) and other colour sectors are outside this veto. The regional charges and finite persistence of their identification supply neither an independently measured breakup energy nor proof that the same nine remained bound.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.triple_charge" --mounted
.venv/bin/python -B -W error -m "$p.test_veto"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_triple_charge" "$p.test_veto"
~~~

Omit `--mounted` to replay the deposited chart. Both receivers share the same propagation in the joint test.
