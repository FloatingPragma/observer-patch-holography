# Three clock readings on a charge returned to the same owner

On a Level 202 six-owner circuit, a receiver can distinguish three energies with the same negative charge resting at its home. One complete tour by a colour charge changes the three relative readings from **0, 1.5, 1.5** to **0, 0.5, 2.5**. The three readings persist when the negative charge is taken off the circuit. The local electric meters on the six links account for the entire splitting. With all six exchanges running, the three lowest lines are also resolved and have different spacings on the two field preparations. [Native receipts](native.json) · [Clock and spectrum results](results.json)

## The observer comparison

Owners 1557806150 and 1557806151 repeat their recorded rank-49 vacancy–double birth on fresh compensated copies. They herald the negative lower, park its neutral sibling and deliver the lower to 1557806148. This is Mario's balanced six-owner source. We reread 16 gateway records, the birth, and two additional clock gateways from the mounted `20261203-electric-seams-v1/level202-r7904` archive. Its manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Four sharp birth branches converge to the same loaded material and electric readings. The Collider kernel matches the live deployment at SHA-256 `2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916`. [Original charged source](../../../../../openwave/row_02/electron_weighing/free_scale/README.md) · [Native replay](native.mjs)

The receiver compares opposite tours and a parked arm. The stock returns home before the timed dwell. A complete clockwise tour adds three charge thirds to each of the six oriented electric meters. After the dwell the apparatus reverses the tour, restoring all complete words before interference. Calibration copies retain the path receipts. The coherent signal copies erase them. The electric factor of c4 runs during the hold, with the magnetic factor and other material bookings parked. The coupled freely advancing field is a different exposure. [Field law](../../../../../SPEC.md#declared-construction)

Two disjoint neutral vacancy–single gates at owners 1557806863–1557806861 and 1557806905–1557806858 supply the clock. Their transfer probability is $\sin^2(t/2)$ on the calibrated rising branch. We use one unit of the c4 electric action per neutral exchange action. The Ramsey quadratures give the phase relative to the parked branch. The independent sharp work readings bound the absolute rate by 2.5 in these panels, so the three specified dwells have no phase wrap. At the two-thirds-action training dwell, a sample of 4,194,304 model draws per probability resolves the two nonzero rates as **0.49269–0.50749** and **2.48223–2.51771** on the negatively wound colour preparation, with simultaneous 99% coverage. Both readings predict the independent one-action hold. The coherent probabilities and draws are model calculations. The archived observations establish the geometry and source. [Clock acquisition and holdouts](measure.py)

Three controls identify the energy source. Reversing the one-third colour circulation interchanges the two signed frequencies. Sending the neutral sibling gives zero for every winding. Sending the tagged negative from the circuit to 1557806151 before the dwell leaves both frequencies intact. At that off-circuit station the negative stock and every incident electric meter have identical readings on all three branches. Subtracting the independently computed work on the six rim meters leaves zero separation. Any common energy per charged stock cancels between the two arms.

## The finite comparison

Let $g$ be the initial oriented sum of the six electric readings in thirds. For winding $w=-1,0,+1$, the change in the c4 field energy above the common baseline is

$$\Delta W(w)=\sum_{j=1}^6\frac{(E_j+3w)^2-E_j^2}{36}
=\frac32 w^2+\frac{g}{6}w.$$

The gaps give the scale- and offset-independent laboratory span $(m_\tau-m_e)/(m_\mu-m_e)=16.89371$–$16.89542$. For $0<|g|<9$ the model span is $(9+|g|)/(9-|g|)$. For $|g|>9$ it is $2|g|/(|g|-9)$. Reproducing the laboratory range requires $|g|$ strictly between 7.99405 and 7.99416, or between 10.20842 and 10.20857. Starting from the balanced preparation, every native booked stock current changes the sum by an integer when field advances are parked. The exclusion therefore covers every such integral preparation of this echo. At $|g|=0$ or 9 there is a repeated reading. An initially supplied continuous circulation or another field calendar falls outside this arithmetic conclusion. [Lean proof](WindingClock.lean) · [Laboratory lepton values](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## After releasing all six exchanges

The same unique lower can propagate and change its winding. Its winding integer and occupied position give one joint record $n$ for every directed hop. On this invariant space, removing a common constant leaves off-diagonal couplings $-1/2$ and the electric energy of the particular held word on the diagonal. The Collider verifies 73 successive positions for each preparation. The formula for their field readings extends to every integer by repeating a circuit. Two independent numerical propagators agree on the return probability at the first clockwise gate. At 13 calibrated actions that probability is 0.01393 on the balanced release, and 0.07127 or 0.44143 after opposite colour tours.

We measure energies from the mean energy of the sharp launch. We include every line below the larger electric work of one full tour in either direction. Exact rational Sturm counts certify the infinite-circuit eigenvalues in this window. Cutting either end of a finite interval lowers the corresponding diagonal by 1/2 for the lower bound, and the exterior is above the window by the field-energy inequality. Dirichlet checks on the two sides of the first clockwise gate certify nonzero local spectral weight of every listed line. These are predicted lines of the released, field-confined charge.

| Initial circulation | Lines and triplets in the window | Span of three lowest | Closest energy span |
|---|---:|---:|---:|
| 0 | 11 lines, 165 triplets | 2.50935 | 11.87874 |
| +6 or −6 | 16 lines, 560 triplets per polarity | 1.72095 | 16.77432–16.77437 |

Every triplet misses the experimental interval even with a freely chosen common rest zero and unit. Taking the lines as positive square roots of energies instead also misses the experimental root span. The sharp winding energies are strictly convex in the winding integer. The released energy window is finite and the full ladder has higher lines. These checks concern a single material source in a controlled electric environment. Mario's latest leaf calibration independently localizes a phase to a measured electric link. The proper-time internal-action theorem needs a further identification of material phase with rest energy on the specified clock. [Mario's charged-bridge calibration](../../../../../openwave/experiments/shared_source_closure/LOCAL_READERS.md) · [Finite proper-time theorem](../../../../../../../../Lean/Geometry/ProperTimeInternalAction.lean)

From the research repository root, with SciPy, NumPy and Node installed:

```sh
d=model/candidate_laws/reciprocal_seam/particles/standard_model/charged_lepton_comparison/three_measurements/clock
run='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904'
node "$d/native.mjs" ../large-defect-collider "$run" > /tmp/oph-clock-native.json
cmp "$d/native.json" /tmp/oph-clock-native.json
python3 -B "$d/measure.py" /tmp/oph-clock-native.json > /tmp/oph-clock-results.json
cmp "$d/results.json" /tmp/oph-clock-results.json
proof="$PWD/$d/WindingClock.lean"
(cd ../everything-settles/lean && lake env lean "$proof")
```
