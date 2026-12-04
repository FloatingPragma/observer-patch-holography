# Can an outside observer read both birth currents?

Observer 1597173373 can recover both birth currents from six readings on its seam with 1597173365 when a first-birth endpoint transmits its local result. Four other windings may arrive in the same booking. With the transmitter parked, every one of the five exterior receivers loses the first current and sees exactly the same probability law under the ordinary and held source preparations. Both experiments use the same free field update and the same five receiving seams. [Decoded currents and resolution](source-decoding.json) · [Facing seam records](native.json)

## Preparation and local records

Use the seventeen enrolled faces, 85 seams, five sender reserves and six source owners of the Level 202 survey. The ordinary release is `20261203-electric-seams-v1`, with manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at 7,904. These experiments run on fresh Collider replicas of the common aperture. Both copies of every seam reading agree up to the orientation sign. Readings below use the lower-to-higher address orientation in units of e/3. Each receiver can obtain that value from its own facing copy. Its appointment labels the successive reads in this circuit. [Original run and wiring](../../row_26/instrumented_survey/wide-readings.json) · [Acquisition and pinned native readers](acquisition.mjs)

Start with the parked archive field, remove the recorded increments on the two primary birth bonds (3 and 0 in the stated orientations), then execute the five booked repairs on the selected sharp opening. The initial twelve coarse openings have 132 fine-stock preparations. Each has two four-term birth repairs with distinguishable coin and stock outcomes. The native comparison retains all 2,112 records, including zero transfer. The resulting signed currents on 1597173349–1597173351 and 1597173354–1597173365, denoted \((i,j)\), each take the values \(-1,0,1\) in units of e. The ordinary mixture gives equal collar signs with probability 6/11. The held mixture changes that fraction to 25/44 and retains every within-sign weight. The remaining stocks and non-birth seam references use the registered pilot preparation. [Prior source and energy calibration](../../row_26/instrumented_survey/README.md#an-indirect-source-measurement-with-an-ordinary-material-standard)

## One missing current

The second birth writes on the boundary of face 0. No active face touches the first birth seam, although each of its two owners belongs to an active face. Consequently the first electric increment cannot enter a circulation on this aperture. Each free update reads only its face boundaries and writes only on them. Induction keeps any difference confined to that omitted seam, which is also absent from all five read heads. This remains true for every booking of the intact free circuit and arbitrary common sequences of source-independent windings. A controller supplied with different source-local records falls outside the common-sequence hypothesis.

Read all five raw seam histories across the nine current pairs and both signs of each of the five individual launches. There are exactly three background histories at each head, one per \(j\). Within either collar class its probabilities for \(j=-1,0,1\) are \(1/4,1/2,1/4\). Reweighting the agreement produces no change in the raw five-head distribution, including arbitrary correlations between those five histories. Matched signed probes remove the response to \(j\) as well. This excludes every readout of those records as a discriminator of this held source with common launches and fixed bookings. Changing the field kick from \(1/3\) to \(1/2\) changes the acquired signal templates on the same faces and seams. [Signed and changed-gain records](native.json) · [Decoder](source_decoder.py)

## A transmitter operated by a birth owner

After the primary repairs, 1597173351 has its facing electric reading and shares complementary stocks 4 and 5 with 1597173349. Owner 1597173351 borders face 7. When its own current is zero it leaves that face alone. For either nonzero result it books the same reversed winding starting at its own address. It makes a complete exchange tour, swaps with its birth partner, reverses the exchange tour and swaps with that partner again. Which stock makes each trip determines the sign of the outgoing electric winding. All sealed stock labels return to their starting owners. Direct reads on all 85 seams give exactly \(i\) times the independently calibrated fifth-station signature on each of the 528 distinct stock exits of the 132 openings. The local trigger and circulation are supplied parts of the transmitter. [Native exchange sequence and stock checks](acquisition.mjs)

Reserve the fifth winding for this signal. The other four stations can add independent marks. For receiver \(k\) let \(b_k\) be its calibrated 37-reading zero-current, zero-winding history, \(g_k\) its unit second-birth response and \(s_{ka}\) the five calibrated unit windings. The field step is linear and each winding restores the material. Thus its raw history obeys

\[
Y_k-b_k = j g_k+\sum_{a=0}^3 n_a s_{ka} + i s_{k4}.
\]

The six columns have rank six at every one of the five individual heads. Their first independent rows extend to bookings 7, 7, 6, 8 and 9 respectively, in installation order. Each receiver solves the same six-amplitude problem using only its signed readings. To test that identification, execute the booked exchanges with all four independent marks \((-1,1,1,-1)\) superposed and with all four parked. Every receiver recovers both primary currents across all nine source classes in both experiments. Assigning an unknown fifth nuisance mark would identify only its sum with \(i\).

Six separately selected appointments improve resolution. For 1597173373 they are 3, 26, 28, 31, 34 and 36. The largest absolute row sum of their inverse response matrix is below 22. If the measured raw and zero-reference values each err by at most \(1/128\) of an e/3 unit, the amplitude error is at most \(44/128 < 1/2\). Rounding therefore recovers these integer marks and currents. This bound assumes the response templates are exact for the stated electrical preparation. The other receivers have their own measured sensitivities. [All five inverse bounds](source-decoding.json)

Retaining every zero-current record, each receiver reconstructs a current covariance of \(1/44\) e² in the ordinary book and \(3/88\) e² in the held book. The difference \(1/88\) e² identifies the source contrast previously weighed on matched copies. Its appearance at a distance has a specified mechanism, the conditional winding on face 7. The source-independent winding templates persist across the switch. An optical prediction for the same source still requires the relation from its measured material energy to the metric and from the propagation instrument to clock or bearing readouts. [Material energy and equal-current control](../../row_26/instrumented_survey/ordinary-stress.json)

Reproduce the acquisition from the OPH root with the Collider checked out as a sibling repository, or pass its root with `--collider`. The decoder also runs directly from the deposited native records.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.native --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.source_decoder --verify
```
