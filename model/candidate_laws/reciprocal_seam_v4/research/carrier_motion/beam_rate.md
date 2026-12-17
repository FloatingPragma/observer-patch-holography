# Does the GHI source shift the first passage of a charge?

**G records the first vacancy about half a write earlier on one group than on the other.** The earliest two hit rates agree. A dimensionless comparison on G's own record changes even under independent changes of origin and time unit. It predicts a separate timing at I. The earliest arrivals and the mean return at V stay fixed. The result measures a change in coherent passage with a specified detector.

[First-hit records](beam_rate_passages.json) · [Timing comparison](beam_rate.json) · [Calculation](beam_rate.py) · [Interval and control checks](test_beam_rate.py) · [External observations](beam_field.md#eight-contacts-and-the-entropy-comparison)

## 2a · One target per trial

Use [the same path and initial choices](beam_parity.json) on Level 202, radius 3000, release **20261203-electric-seams-v1**, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. G, H, I and V are 1549354373, 1549354375, 1549354418 and 1549354372. The archive supplies the contacts. The probabilities below come from simulated follow-ups. Apply the [two earlier parity questions](../../openwave/row_26/blank_capacity.md) for the selected and remaining groups. Transfer only the local GHI input to the passage experiment. The detectors have no access to the labels. Repeat on the held variations without the parity questions. This assumes that the earlier outside history has no additional effect after transfer.

Start the same way in both groups. I, G and H each have a colour carrying one positive charge unit and V has a vacancy. Hold the exterior fixed and start all three internal link readings at zero. Release the registered GI, GH, VH sequence in priority order and repeat. Each observer counts its own continuing writes including waits from the agreed release. No one chooses a route, supplies a kick or waits for a reporting threshold.

* On each copy **one** target checks for a vacancy after each incoming opportunity. Record the first hit. A miss preserves coherence within the occupied alternative. Count the misses too.
* G checks after GH at 2, 5, 8, 11, … . Since the vacancy starts at V, a first visit to G cannot come from I. The check at two is certain to miss. H checks after VH and I after GI on separate releases. The first possible arrivals are H at three, G at five, I at seven.
* V checks after VH at 3, 6, 9, … on yet another set. The return convention includes an initial stay. Every copy uses the same launch and the same schedule.
* The first inspection and its misses affect the next probabilities. The [electric records](beam_field.md) used one unmonitored release per stopping mark. In particular the earlier G reading at five here changes the meaning of the stop at eight.

| Target | Selected mean writes | Remaining mean writes | First nonzero frequency in either group |
| --- | ---: | ---: | ---: |
| H | 6.000044740 | 6.000044740 | .49999627 |
| G | 12.560400981 | 13.060522590 | .24999627 |
| I | 25.423407969 | 25.432554912 | .12499720 |
| V | 12 | 12 | .50000373 |

The first two G hits at five and eight have probabilities .249996271679 and .311235947489 on **both** groups. The first detection at eleven occurs with probability .108140821508 for selected copies and .097732938711 for remaining copies. All probabilities refer to all launches. No division by the number reaching a stop occurs.

### Two paths to the second hit opportunity

Let \(a,b,t\) be the two stay amplitudes and the transfer amplitude in [the one-contact calculation](beam_probe.md#2a-and-2b--does-a-charge-move-on-the-shared-vh-link). The states with the vacancy nearer and farther from V have stay amplitudes \(a\) and \(b\) respectively. Write \(z_e=\exp(-i/108)\) and \(p=|t|^2\). At five there must be two transfers, giving \(p^2\). After missing G at five there are two routes to a first hit at eight.

* Move at three. The vacancy stays at H through five and six. The GH visit at five sees a vacancy. The extra electric cost runs through four and five.
* Stay at three and move at six. The GH visit at five compares two colours by \(U_X=(I+iX)/(1+i)\).

Removing common factors, the alternatives are \(b z_e^2 I\) and \(U_X\). The three-colour input is central and has GH odd \(1/3\) on both arms. Thus
\[
 \Pr(T_G=8)=|a|^2p^2\left[1+|b|^2+
 2\operatorname{Re}\big(\overline{b z_e^2}[1-(1+i)/3]\big)\right].
\]
The later coherent alternatives can compare three-colour cycles. Resolving the vacancy at every contact removes them. In that control the two surviving vacancy positions before GH, V and H, propagate after a miss by
\[
 \begin{pmatrix}1-p&p(1-p)\\p&(1-p)^2\end{pmatrix}.
\]
Starting at V before write two, summing all survivals gives \(9/p-4=14.00013422\) G writes on both arms. The [independent check](test_beam_rate.py) sums the resolved transitions on the four sites. This is a different monitoring protocol.

### Why every launch counts

For an independent calculation propagate four vacancy positions and six orders of the colours. The vacancy fixes the electric field along the path to V. On a shared terminal vacancy, two orders contract with weights \(1,1/3,1/9-2z\) according as the relative permutation is the identity, a swap, or a three-cycle. Here \(z\) is the [switch excess](beam_survey.md) and equals \(1/18,0,-1/9\) on the selected, unprobed and remaining groups. Divide the matrix of these weights by six to obtain \(W\). This is a positive Gram matrix of trace one. The six possible initial orders give equivalent statistics by common permutation of the names.

Let \(f\) be the first scheduled inspection, \(Y\) the isometry from the launch space of six orders to just before that inspection, \(Q\) the miss projector and \(T\) the subsequent free cycle. For \(A=TQ\) the chance of missing \(k\) inspections is \(s_k=\operatorname{tr}(W Y^\dagger(A^k)^\dagger A^kY)\). Consequently
\[
 \mu=f+3\sum_{k\ge1}s_k .
\]
For all four detectors [2048-bit interval arithmetic](test_beam_rate.py) gives \(\|A^{64}\|_F^2<.0082\). Thus \(s_k\le .0082^{\lfloor k/64\rfloor}\). Eventual detection has probability one. Summing \(k=0,\ldots,511\) by doubling and removing \(s_0\) leaves under \(5\,10^{-15}\) write in the mean. This checks all twelve reported early probabilities and all three group means against the separate sector calculation over 448 inspections. Its survival tail after 448 costs under \(4.83\,10^{-13}\) write. For the raw uncensored moment sum add the missed mass times the final scheduled time, giving total omitted mean below \(4\,10^{-12}\) write. This is a numerical bound, without finite-sample error or detector imperfections.

Two comparisons are available without long sums. At H every miss leaves the vacancy at V, so each fresh opportunity has conditional probability \(p\). The mean is \(3/p\). At V put \(D=I_4\otimes W\). Centrality makes \(D\) commute with the cycle. With \(Q\) now the V miss projection, the starting input is \(D-QTDT^\dagger Q\). Successive powers of \(QT\) telescope on this difference. The vanishing tail gives total survival sum including the launch equal to \(\operatorname{tr} D=4\). The mean is exactly twelve on this return convention.

## 2b · A prediction independent of affine time conventions

For receiver \(j\) write \(t_1,t_2\) for its first two possible arrival marks. Use the statistic
\[
 R_j=\frac{\mu_j-t_1}{t_2-t_1}.
\]
Any positive affine regraduation of that receiver's own clock cancels. At G, \(R_G\) is 2.520133660 and 2.686840863 respectively. The difference is \(-.166707203\). Altering a single clock rate or adding a constant delay to every time stamp cannot produce this difference. Keeping the source fixed and changing only the monitoring can change it.

The full matched family varies in one local direction. A first-hit probability at a specified mark, with the prescribed prior misses, is a linear measurement of the launch. The tail bound allows the same comparison for the mean. Each derivative per unit switch is therefore six times the selected minus remaining mean. The resulting slopes are −3.000729655 at G and −.054881656 at I, giving \(\delta R_I=.018289437\,\delta R_G\). The input transfers, earlier marks and probe schedules are fixed. No fit uses the later test settings.

On independent copies A and C read the terminal H vacancy at eight as in [the field survey](beam_parity_score.json). Divide the high-minus-low difference by the receiver's split calibration to predict the switch change, then multiply by the G slope. Use G alone to predict I. The table expresses each change in the target's own writes.

| Variation | G from A | G from C | G observed | I from G | I observed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both | −.00601997 | −.00601885 | −.00601953 | −.000110094 | −.000110094 |
| Opposite | −.00277997 | −.00277762 | −.00277786 | −.000050806 | −.000050806 |
| GHI only | −.00380135 | −.00379948 | −.00380145 | −.000069526 | −.000069526 |
| BFA only | −.00000237 | −.00000001 | 0 | 0 | 0 |

Using the external frequency tolerance \(6\,10^{-7}\) and the [same ratio bound](beam_survey.md) gives absolute prediction error below \(3\,10^{-5}\) G writes with the ideal timing calibration. Separately, an absolute error below .25 write per G group mean distinguishes the observed half-write split. Matched variations require finer resolution. An inefficient detector can move the first-hit distribution. The test assumes ideal repeated inspections preserving the miss subspace.

**Scope.** This is a timing measurement of a vacancy passing through an interacting medium. The result goes beyond a single change of hit intensity and leaves the earliest possible arrivals intact. The durations are measured on distinct cohorts. There is no shared proper clock or length conversion. For the [complete trace test](beam_survey.md) the new ratios establish no independent lapse. A next test would require a clock comparison insensitive to the route measurement, such as an independently calibrated periodic pilot checked against both endpoint clocks while the charge monitor is varied.

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
python -B ../large-defect-collider/science/paired_space/beam_rate_passages.py --rer . --verify
python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.beam_rate | cmp - "$k/beam_rate.json"
python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$k/test_beam_rate.py"
~~~
