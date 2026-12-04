# What does the sender's clock actually time?

**It can time a passive return without a remote reply. It does not thereby time a direct light ray.** In a Level 202 experiment the first two cross-returns can be read as positive de Sitter curvature. That interpretation predicts 7.94670 for a held reading of 8 in the same local units. The failure has an exact six-line proof. Neither a correction to the seconds per tick nor a longer journal wait changes it. [Signed field and clock receipt](passive-front.json) · [Lean proof of the held inequality](PassiveHeld.lean)

## One clock and no remote reply

Use the radius-3,000 preparation from `20261203-electric-seams-v1`. Its manifest has SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The program verifies the separate hash of its 27-face chart. Sender **1597173437** reads the private rim seam shared with **1597173439**. A commissioned charged-stock circuit closes around the source face before release. After completing the circuit the stock and enclosed charge are restored, and the two signs of the winding give opposite electric contrasts. All the following updates use the existing free two-kick law with no driven return.

For one target, compare the signed source word with that face active and omitted from the free chart before launch. With two targets, use four such preparations. Subtract both single-target readings from the both-target reading and add the neither-target reading. Before a path could visit both faces this contrast is exactly zero. This signal is a comparison across matched preparations. It does not identify one single-shot echo taking one ordered route. Separate launches in each cross direction give the same leading step in both orders.

At every appointment on the full positive reference arm, the sender records the signed flux and a material-hand bank before selecting any return. Each clock bank comprises the two quadratures of both known gaps, sampled on modeled independent preparations. The hand advances by the commissioned \(\pi/6\) per field update. The decoder enumerates windings from the two gathered phase banks and a registered clock window, without using the number of field updates as elapsed time. In a simulated delayed-copy control, holding each mixed return record for two extra appointments preserves its stored phase. Polling the hand at the later readout instead shifts the time by two pulses. This is a control of the capture and copy distinction, not a measurement of the production journal's scheduler. [Paired source acquisition, winding decoder and interval reduction](passive_front.py)

| Prepared range | First return with one target on each arm | First contrast requiring both | Inferred cross time after subtracting radial legs |
|---|---:|---:|---:|
| Near | 4, 4 | 5 | 1 |
| Middle | 8, 8 | 12 | 4 |
| Far, held | 12, 12 | 20 | 8 |

The table uses local update units for the exact signed interface. At the simulated clock precision the inferred dimensionless curvature parameter \(x=Hd\) from the first two rows is enclosed by **[1.82868, 1.84256]** under the fixed-bearing interpretation. The held contradiction survives the simultaneous 99% modeled clock intervals. The field is a separate readout. The held leading contrast has magnitude only \(4/150094635296999121\), about \(2.67\times10^{-17}\) in native flux units. It does not reach either modeled flux threshold of \(10^{-7}\) or \(10^{-5}\) anywhere in the recorded window. A sharp rational comparison detects this onset in the model. We have not measured it with a finite-precision physical flux detector.

## Why the first two readings can fool us

On a passive fixed chart, let \(G=C^\mathsf{T}C\) be the oriented face Gram matrix. For a source winding the changed electric word is \(CP_n(G)e_0\) at update \(n\). The leading term of \(P_n\) is \((-1/9)^nG^n\). The return seam is private to the source face. Terms at that seam are walks beginning and ending on the source face. Removing a target removes the walks through it. The first term that visits all declared targets is a shortest such walk. Its shortest paths cannot cancel since the shared-rim off-diagonal entries are all −1, with a common leading-coefficient sign. The first return for one target is therefore twice its face-graph distance. Visiting two gives the sum of the two radial distances and the shortest cross distance. No waiting relay is needed to produce these graph times.

Now try to use those times as direct optical lengths on fixed bearings with radii \(d,2d,3d\). Flat optics needs twice the near chord at the middle radius and already fails. For positive de Sitter curvature let \(x=Hd>0\). The near and middle readings give \(\sinh x=2\cosh x\sinh(x/4)\). The de Sitter third prediction in hyperbolic-sine units is then \(\sinh(2x)-\sinh(x/4)\). The third record requires \(\sinh(2x)\). They disagree for every \(x>0\). This is a failure of an interpretation of the first fronts, not of the capacity formula or of the underlying electric update. The known distinction between the lattice support front and the long-wave cone is relevant here. [Held proof](PassiveHeld.lean) · [Separate leading support and long-wave tests](../../row_21/signal_order/PHASE_FRAME.md)

## A clock driven by the same electric update

On the wider radius-7,904 preparation, verify manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` and match the selected 46 seams to their two-ended enrollments. A 10-face aperture lets observer **1557806849** read three signed seams. One carries an autonomous hand with raw readings \(-6,-1,46/9,\ldots\) in native flux units. The other two supply the signal difference. Opposite windings on two neighbouring faces give a shared antisymmetric eigenmode with Gram eigenvalue 7. The hand is a local raw reading. Its calibrated phase uses two successive local observations, not a counter supplied by the experiment. It is identical in every target mask and pulse sign. The signed signal difference cancels the hand exactly.

In normalized units the hand satisfies \(x_{n+1}=(11/9)x_n-x_{n-1}\). Its two-value phase determines the update index uniquely over the declared window. The phase decoder gives the single-target returns **2, 4, 6** and double-target returns **3, 6, 10**. The inferred cross sequence **1, 2, 4** is flat in the first two settings and not in the held third. Positive optical curvature on those same fixed bearings would already require the second cross to exceed twice the first. There is no imposed material-hand cadence in this second result, and no reason to attach a Planck time to an electric phase increment merely because the phase is observable. [Autonomous hand acquisition](autonomous_hand.py) · [Exact same-owner clock receipt](autonomous-hand.json)

These are bounded native-instrument tests, not a measurement of spacetime curvature. For OW‑28 the remaining operation is to select a scale-sensitive **effective optical** signal, with a proved or independently tested link between its propagation and the observer's metric. Merely improving the clock will not turn these lattice support fronts into that signal. No additional SI clock is needed if the OPH material-hand Planck-time assignment applies on the qualified proper-time channel.

## Replay

From the RER checkout with the electric release mounted and the repository dependencies installed:

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_28.radar_chords
python3 -B -O -m "$pkg.passive_front" --verify
python3 -B -O -m "$pkg.autonomous_hand" --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/radar_chords/PassiveHeld.lean)
```
