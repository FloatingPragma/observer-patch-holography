# Which voltage answers first?

**Observer 1557806151 receives the higher-voltage station’s answer first.** On matched copies of one balanced preparation, the two answers arrive 35 and 83 comparison appointments after launch. Removing the reporting and carrier delivery intervals leaves **19 and 25**. The same order survives reversing either response circuit and reducing the detector sensitivity to one millionth of a native magnetic unit.

[Design and route correction](DESIGN.md) · [Exact receipts](receipt.json) · [Replay](echo.py) · [Controls](test_echo.py)

## What changed from the one-way comparison

The [earlier comparison](../README.md) predicted a reciprocal response between faces. Here a receiver must collect six signed reports before it can request a particular charged stock. The stock travels to the receiver, goes around its six-sided boundary and retraces the approach. The field advances after **each** exchange. A second, equally triggered copy parks the stock at the receiver for the six intervening appointments. The sender listens to the difference. This is a computed return on the stated apparatus. The archive supplied the opening.

Use the 188 open hexagons of the radius-24 camera on Level 202, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Station numbers are offsets. Keep the rank-49 branch of probability ½ carrying the negative unit at 1557806150. Both collar outcomes agree. On the first of the 52 [voltage preparations](../../../row_20/CAMERA_VOLTAGE.md), the positive thirds start at 1557804381, 1557804396 and 1557804406. The first supplies both replies on separate copies.

| Observers’ records | 1557804903 on face 15 | 1557806199 on face 77 |
|---|---:|---:|
| Initial voltage against 1557806151, one preparation | 2.10401742 | 0.72989462 |
| Earlier mean over all 52 | 1.22791034 | 0.89551611 |
| First outward signal sample | 9 | 12 |
| Receiver has all reports | 12 | 15 |
| Request length, also the number of approach swaps | 5 | 26 |
| Colour stock ready at receiver | 22 | 67 |
| First return sample at the sender | 32 | 80 |
| Sender has all reports | 35 | 83 |
| Corrected interval | 19 | 25 |
| Half the corrected interval | 9½ | 12½ |

The initial voltages are calculated by the earlier unit-weight circuit method on the actual three-reference opening, before moving a reference. Moving the colour changes the local electric readings. Both reply arms make the same approach and restore the original stocks. No claim of a static voltage throughout the reply follows. The original design forbade a route via the receiving rim. This isolated 1557806199 entirely. The corrected design allows that route on both arms. The common travelling current cancels in their comparison.

## How each station recognizes the answer

The emitter sends the negative stock once around face 67 before starting its count. A matched blank does nothing. On each face the six owners send their signed seam differences around the shorter rim arcs, at one enrolled link per appointment. The longest report takes three appointments. From a zero opening contrast the coordinator adds minus one third of the six signed differences to its previous reconstructed reading. It needs a complete packet at every preceding comparison. The trigger uses only these records. Neither the internal magnetic register nor a path length can trigger it.

A request advances to the colour holder along the reverse of its booked approach. The holder delivers the colour by successive exchanges. The return starts with the first rim swap after delivery. A full circuit restores the rim and the colour goes home. The matched silent arm makes the identical delivery and restoration. At the emitter the first reconstructed signed differences for the two replies are $-1/1162261467$ and $4/847288609443$. The latter is only $4.72\times10^{-12}$. The exact arithmetic retains these small signals. A physical detector would have to resolve them against the common background.

The arithmetic uses the [specified free update](../../../../electric.py) with common denominator $9^n$ after $n$ free comparisons. The tests repeat both signed return directions and the grouped exchanges using the registered field code on the isolated difference, checking its internal register only in that separate audit. Common charge motion and launch backgrounds cancel by linearity on the fixed chart.

## Clock and detector controls

The emitter counts continuing comparison appointments on its own copy. For a request path of length $k$ and additional recorded wait $w$, subtract $3+3+2k+w$ from the arrival count. The two reporting queues are simulated. The request is modelled by its prescribed relay delay along the recorded path. The controller, equal appointment rates, ability to compare matched copies, zero extra trigger time, per-link latency and continued access are supplied. No time conversion from the [separate material clock](../../../row_27/quantum_transfer/SPECTROSCOPY.md) enters. If each subtracted interval had an unknown fractional error bounded by $\delta$, at fixed arrival counts the corrected difference of six would be uncertain by at most $(16+58)\delta$. Thus $\delta<3/37$ would suffice to preserve this ordering. No such accuracy on independent physical clocks was measured here.

* Delaying the reply by three increases both arrival counts by three. Reversing the rim reverses the first sign with unchanged timing. Removing the launch, withholding one report or suppressing the circuit eliminates the echo.
* Reversing all integer address labels while carrying the paths and orientations with the observers leaves the complete readings unchanged. The two face distances in the adjacency graph are 9 and 12. Completing the rim between two free steps gives corrected counts 18 and 24. One swap per appointment gives 19 and 25. The initial outward front agrees with the path count. The actual return also depends on the delivery of the current.
* At absolute threshold $10^{-12}$ the first times agree with the exact fronts. At $10^{-6}$ the corrected intervals are 26 and 42. At $10^{-2}$ neither answer is detected within the two 32-sample leg windows. The first receiver still triggers at sample 28. The second receives no qualifying outward signal.

For any nondecreasing voltage as a function of the corrected time, one voltage error must reach at least half the inverted difference, **0.68706140083** in the selected preparation. This tests a specific time label on two previously selected sites. It leaves independent range calibration, the response to other reference placements, exclusion of angular dependence and a proper-area survey open. OW-20 stays Partial locally with an expected 🚧. The test supplies no independent value of α.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.experiments.ranged_voltage.return_pair
python3 -B -m "$p.echo"
python3 -B -m unittest "$p.test_echo"
~~~
