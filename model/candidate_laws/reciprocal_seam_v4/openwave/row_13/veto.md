# Can earlier fragments imitate a returning triple signal?

**One fixed comparison can recover the six launch amplitudes and the stop on 600 per million original trials at each of 32 stops.** In this simulated experiment it rejects each of sixteen minimum-price splits at every allowed age separately. A different [charge measurement](triple_charge.md) also identifies the three individual terminal charges through count 64. [Widening the split test](extended_veto.md) changes the usable count range.

[Plan](veto_plan.md) · [Probabilities](veto.json) · [Calculation](veto.py) · [Checks](test_veto.py) · [Calibration by ordinary ports](veto_ports.md)

## The comparison on the holders

Use the [six signed launches](escape.md#one-launch-and-one-release) on the Level 202 guide from 1557806156 to 1557806862. Release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and priorities. These are simulated follow-ups, with parked faces, fixed exterior and every internal contact active. The compensating tenth stock can move. Each fresh copy runs for 4, 8, …, 128 continuing counts including waits. Withhold both the launch and the stopping count from the receiver.

At the end, order the ten occupied reports by position. Require the first nine to fit in ten consecutive holders. In each consecutive triple among those nine require two colours, one weak response and odd exchange of the two colours. The three commuting odd comparisons pick one ray on the five-dimensional signed colour space. Keep the electric writes. The N bank has a neutral companion and hence charges (+2,−1,−1) in some order for the triples, in thirds of e. In P the companion has charge −3 and the charges are (−1,+2,+2). Each bank has 30 possible occupied sets, three minority positions and 27 weak placements, giving 2,430 directions. Leave the detailed placements, signs and alternative banks coherent. The two banks can be measured separately when testing only their summed pass rates.

Challenge the receiver with two [neutral colour determinants](escape.md#the-price-that-the-observers-can-certify) separated by vacancies at 1557804864 and 1557804352. Their squared cut sum is 12. Denote the isometry from the sixteen alternatives by J. The eigenvalue of the fourth matching H₄ is 1/9 on this space. Use the same condition for the challenge even at other matchings. It need not minimize their price.

## A detector specified before looking at the launches

In each bank T form B from the columns T U J, where U is the free propagation from each possible split time to the terminal count. The four-step schedule fixes U by the age alone. Ages 1 modulo 4 have an extra first visit comparing the two vacancies, just a common factor exp(−i/9). The other ages give 33 + 32 + 32 = 97 settings and 1,552 columns per bank. Let P remove their span. The separate tests use the complement of each bank's own span. The [earlier comparison](common.md) removed only the combined contribution of a different monitor and used a different terminal aperture. Its 8.5% rate answers a different question.

Observers can calibrate each column in a common terminal basis with yes rates and pairwise sign and quarter-turn comparisons on fresh copies. An arbitrary overall phase per challenge column, even a unitary basis change within an age, leaves BB† invariant. This does not require phase locking two releases of different ages. Relative phases *within* a column and coherent control of the retained writes matter. A private copy of an address or colour destroys that calibration. These are supplied interferometers. Neither coherent preparation nor the receiver was found in a settlement record.

Freeze P, then test the six free launches at each stop. Combine the two banks' pass probabilities. The [36 frequencies per stop](escape.md#how-36-binary-frequencies-suffice) give the worst case over **all** input superpositions. Integer principal minors on the rounded frequencies certify rates above .003 at every stop and above .005 at every stop from 48 through 128. The lowest rates are .0030801 at 24 overall and .0051681 at 76 in the latter interval. Absolute error ε per frequency costs less than 16ε in either bound. This first detector had no access to the six launch columns during calibration.

## A second detector trained to identify the stop and input

For each bank stack the projected free columns P T Xₜ from all stops t. Remove the span of the 96 columns launched in the opposite class by a second projector Q. Write Z for the 96 corresponding-class columns after both projections. For p = .0006 the successful comparison on each bank is

    R = √p (Z†Z)⁻¹ Z† Q P T.

The least eigenvalues of Z†Z are .00070174 and .00106051. Thus the norms are about .925 and .752. Combine the two outputs in orthogonal subspaces of one register with 32 count slots and six input labels per slot. A failure flag completes this contraction. On success one may read the count and input label, or compare the returned signs using fresh copies. A sharp record of the label would preclude the latter check. The probabilities include all misses.

Both projections remove the output directions with singular values above 10⁻⁹. Each B contributes 1,432 directions, with smallest included value above .000769, and Q removes 94 more. The summed residual intensity of the split columns is below 10⁻²⁰ before and after decoding. As a control the terminal tag alone passes the uniform 128-count split mixture with probability above .005 in each bank. These are numerical ranks and residuals. The frequency test below can certify a fixed implementation without asserting an exact physical zero from a numerical cutoff.

## How to bound the answer after monitoring

On separate launches check for J after each count. Retain only the negative answer I−JJ†, without resolving anything within it. Let Fₜ, Gₜ be the unmonitored and surviving maps to the terminal system, including the full success amplitudes per original trial. Before the receiver their difference is

    Fₜ − Gₜ = Σⱼ Uₜ,ⱼ J Hⱼ,          Σⱼ ‖Hⱼ x‖² ≤ 1

for every unit launch x. Here Hⱼ is the first positive amplitude after earlier negative answers. Insert the two complementary projections successively to get the sum. The norm bound telescopes by orthogonality. No first positive is possible at a fourth visit because that visit preserves J and its complement. The input starts outside J. Thus at each stop the possible first hits use distinct members of the 97 settings after the age reduction above.

Let h be the receiver's **total** success probability averaged uniformly over all 1,552 separately prepared challenges, counting both banks. The squared Frobenius norm on this column list is 1,552h. After decoding, the difference in amplitudes has norm at most √(1,552h), even if different first hits have unrelated phases. The bound needs the same receiver and subsequent free propagation on the challenge and first-hit branches. It does not cover a disturbance left by the negative monitor.

At each free stop let pₜ be the pass rate on the uniform six-input mixture and bₜ the unconditional rate of a successful maximally entangled comparison with the input reference in the correct slot. [Sign and quarter-turn tests](veto_ports.md) suffice. Start with a normalized entangled input. Project the unnormalized successful branch onto the desired reference pair, retaining any apparatus register. The projected component has norm √bₜ. The remaining component has norm √(pₜ−bₜ), so the deviation on any one input has norm at most √(6(pₜ−bₜ)) by the Frobenius bound. Project the monitored output onto the intended answer and apply the triangle inequality. Its probability per original launch is at least

    max(0, √bₜ − √(6(pₜ−bₜ)) − √(1,552h))².

For bₜ ≥ .00059, pₜ−bₜ ≤ 10⁻⁶ and h ≤ 10⁻⁸ the result exceeds **320 per million**. With h = 10⁻⁶ the bound can vanish. These are sufficient calibration targets. No experimental counting precision or formal error enclosure of the simulation is assumed.

## Limits and falsifiers

* On the first lexical split with the same two vacancies and squared cut sum 14 at age 128, each bank passes more than 27 per million. On the first minimum-price split at age 132, each passes more than 38 per million. At 132 the free A launch in either class returns a wrong count in its own bank more than 100 times per million.
* The monitor limits one specific history on **monitored copies**. It cannot identify the trajectory of an unmeasured copy. Even on monitored releases a different gap, a higher price or a different colour arrangement can occur. Recoverable information could travel in several pieces. Binding of the nine, conserved work of separation and the rest energy remain open.
* The charge labels come from the declared dictionary. The positive result concerns their return under free comparison. It leaves the [row 04 scope](../row_04/SCOPE.md) and gauge premises unchanged.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.veto" --mounted
.venv/bin/python -B -W error -m "$m.test_veto"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_veto"
~~~

Omit `--mounted` to replay the deposited path. The second command checks both full receivers with one propagation. The pytest command replays the first 12 counts and checks all stored frequency and error certificates.
