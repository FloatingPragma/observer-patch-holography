# Which source does a remote field receiver see?

**On the same four-holder probe, two different sources first change the vacancy frequencies at six and eight contacts.** The earlier change measures the signed exchange response. The later comparison also resolves the switch measurement used in the local entropy argument. The electric observations require no assumption about a change in geometry.

[Spacetime paper, Propositions N.88–N.90](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=277) · [Colour probe and charge transfer](beam_probe.md) · [Finite identities](BeamField.lean) · [Comparison with the area question](#2b--what-would-the-area-instrument-have-to-read)

## 2a · The same contact path for both questions

Use release `20261203-electric-seams-v1`, seed 2026120202, Level 202 r3000, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. The chart registers G at 1549354373, H at 1549354375, I at 1549354418 and V at 1549354372. On fresh matched copies take the three local colours and a vacancy at V with fixed exterior. Release the path in the order GI, GH, VH and repeat. Let each contact finish before counting the next. A vacancy at a terminal stop is a charge reading. No earlier vacancy is measured in that trial.

Hold the final electric change relative to the parked launch and apply the face operation. A at 1549354394 on port 10 and C at 1549365838 on port 3 separately read the first three signed changes. Weight them by \(-9(1,3,1)/16\), the same current filter as the [signed catalogue comparison](sky_signal.md). The tree fixes one sharp change per final vacancy. Neither receiver needs the particular colour.

| Final vacancy | A at first write | C at first write | A filtered | C filtered |
| --- | ---: | ---: | ---: | ---: |
| V | 0 | 0 | 0 | 0 |
| H | 0 | −.055556 | −.039051 | .325091 |
| G | .006944 | −.055556 | −.125128 | .297254 |
| I | .013889 | −.055556 | −.211205 | .269414 |

These rounded filters use millionth bins of e/3. The gap exceeds .027 at both instruments. The [independent spatial calculation](test_beam_field.py) gives the same four responses within .00000141. The first write at each receiver has a different ambiguity. This makes it possible to test which source is being read.

### Six contacts and the signed colour response

D's two return contrasts give \(\chi=5/6-9D_{11}-8D_{16}\) on separate copies. Write \(X,Y\) for GH and GI exchange and \(P_S=(I-S)/2\), \(R_S=(I+iS)/(1+i)\). After the shared colour history \(W=R_Y R_X R_Y\),
\[
 W^\dagger P_X W=-P_X/8+3P_Y/4+3P_{XYX}/8+3(-i[X,Y]/4)/4.
\]
Thus the three initial odd frequencies and the measured response at D suffice for the interference term at VH. The [matrix check](test_beam_field.py) verifies every entry.

On the two preparations with pair readings fixed, the V frequency rises by \(\delta=.00090746223267\). At the sixth contact I must be occupied and the probability of a vacancy at G is the same on both arms. Only the H and V vacancy probabilities change, by \(\delta\) and \(-\delta\). The signed mean input difference is a single unit H-to-V transfer multiplied by \(\delta\). Read the first-write column. A misses it, C sees it.

| Receiver | Prediction from D and the H pilot | Observed difference of filtered means |
| --- | ---: | ---: |
| A | −.0000354373 | −.0000354424 |
| C | .0002950080 | .0002950058 |

At \(2^{40}\) trials per preparation both [receivers](beam_field.json) distinguish the blank and the two signs from their own histograms. Each inferred V frequency agrees within \(4.06\times10^{-7}\). [Forecast and comparison](beam_field_score.json) · [Reader](beam_field.py)

### What survives in the Maxwell reconstruction?

The difference is a linear measurement of the signed input to the field. On the irregular patch above it is measured at finite resolution. For the [regular continuum construction](sky_signal_train.py) prepare separate copies of the four-holder path with identical priorities and exterior. On the triangular dual lattice take the positive VH change along the first axis. Translate the second copy by six steps along the second axis. [The placement test](test_beam_field.py) checks that the three initial colours can balance against one exterior lower while the three active edges carry zero. The regular continuation, angular frame, time matching and repeated preparations are supplied.

Under the two limits of [Proposition N.79](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=265) replace the two means of 1.5 by two differences of \(\delta\). With \(U=L v_0/(8\pi)\), the polar change in the reconstructed 3+1D electric field tends to \(\delta U/4\). A spare parallel comparison at separation two along the source axis has the opposite sign and the limit divided by Euler's number in magnitude.

| Bearings | Local polar difference | Spare comparison |
| ---: | ---: | ---: |
| 16 | .00000149427 | −.000000487773 |
| 1024 | .00000146328 | −.000000537520 |
| Limit | .00000146080 | −.000000537397 |

Every attempt counts. In the successive limits use \(2m\) independent paths per bearing, spaced by six, at mesh \(1/(mN)^2\). They occupy vanishing diameter as \(m\) increases at fixed \(N\). The angular average then gives the same result. One bounded copy fades. Alternating the transverse frames cancels the leading answer. The signed comparison survives under the prepared alignment. This proves neither the required angular support for one catalogue event nor the existence of an asymptotic particle.

### Eight contacts and the entropy comparison

Use [G's parity records](../../openwave/row_26/blank_capacity.md) from GH and GI on source counts two and three. Form the selected and remaining groups at the reference with weights \(3/5,1,4/5,0\) for selection on answers 00, 01, 10, 11. Both groups have identical one-holder and pair readings. The [matched variation](../../openwave/row_26/matched_sources.md) changes the switch probability \(w\) with real cycle expectation \(1-2w\). For any fixed local affine reading its slope is six times the selected minus remaining mean.

Transfer that local input to a fresh release. The pulse through six depends on pair rates and the imaginary cycle alone. Visit seven can move the vacancy from G to I but has no amplitude coming back from I. The signed difference of the vacancy distributions is therefore zero through seven. At eight GH recombines two alternatives.

The [registered evolution](beam_parity.json) and an [independent calculation with bounded arithmetic](test_beam_parity.py) agree. Summing the products of amplitudes for permutations differing by a three-cycle gives
\[
 {d\Pr(H\ {\rm vacant})\over dw} =
 -{d\Pr(G\ {\rm vacant})\over dw} = .12495177777829\ldots
\]
with zero derivatives at I and V. **The two source measurements are independent.** The V vacancy at six responds only to the exchange direction. The H vacancy at eight responds to both. The two response matrices have determinants of magnitude greater than .0000188 at the given normalizations. In particular, a measurement that identifies the signed exchange at six cannot supply the entropy variation. At eight A sees the switch in its first field write while C misses it.

The [reader](beam_parity.py) predicts fresh GHI comparisons from the measured split. The selected minus remaining H frequencies are .02082528 at A and .02082530 at C. With \(2^{46}\) simulated counts per setting the absolute frequency tolerance is \(6\times10^{-7}\). The [independent trials](beam_parity_score.json) test both signs of each matched variation. Only the GHI arm is instrumented.

| Preparation varied | Predicted change at H from A | A measures | C measures |
| --- | ---: | ---: | ---: |
| Both groups equally | .00025066 | .00025067 | .00025063 |
| Opposite directions | .00011567 | .00011576 | .00011566 |
| GHI only | .00015829 | .00015829 | .00015821 |
| BFA only | 0 | .00000010 | .00000000 |

The largest error across all four vacancy answers and eight stops is below \(2.1\times10^{-7}\). The local input transfer, charges, common blank and the lack of history dependence outside the triple are hypotheses. The detector receives no earlier parity bits.

## 2b · What would the area instrument have to read?

For the [individual class entropy](../../openwave/row_26/class_screen.md) the slope is \(3\log(3)/10\) nats per unit switch probability. For an independent local affine area and volume measurement on GHI, first compare the two conditional mean proper volumes. If equal, stationarity on this variation requires

\[
 \eta (A_{\rm selected}-A_{\rm remaining})=\log(3)/20
 \quad\Longleftrightarrow\quad
 \eta {dA\over d\Pr(H\ {\rm vacant})}\simeq 2.63769
\]
where the right side uses the rounded ratio of the two calibrated slopes. A nonlinear fitted area needs its own derivative. External dependence requires the full matched experiment.

The probe establishes a measurable source for that test. The area, proper volume, their independent calibration and transfer to the same region are open. The electric readings change even at fixed contact geometry. The [six light cones](beam_link.md) use a different preparation. Neither their matter normalization nor a catalogue particle mass can be substituted for this measurement. [Replay](RECONSTRUCTION.md#provenance-and-replay)
