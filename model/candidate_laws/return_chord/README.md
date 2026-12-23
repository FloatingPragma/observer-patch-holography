# Return Chord

[Plan](PLAN.md) · [Derivation](BRIDGE.md) · [Rule](run.py) · [Receipts](measured.json) · [Scorecard](SCORECARD.md)

**Can an observer tell how often a signal went around a corner?** In this experiment a reader can distinguish 19 and 55 round trips using the directions it receives on many independently prepared screens. At 80 homes it cannot distinguish zero from one in the control. This is a measurement of a common pulse count across trials. The observer has no separate measurement of the time spent waiting. The final law remains open.

## One change to the actuator and one new memory

[Return Vote](../return_vote/README.md) uses one of two exact coefficients allowed by the closed bracket on its two rings. We ask the same twelve ports to transport what can be learned from the directional readout on a pentagon. With the original coefficient some signal enters three extra components. The [exact calculation](exact.py) picks the other coefficient, $1-\phi$, by requiring the eight readable components to stay together. This selection applies to the specified two-ring family and the specified memory.

Use that root for every vote and every delivered word. Keep the old exposure $P-\phi$ with the [repository value](../../cosmology.py) of $P$. The bracket coefficient and the hold are distinct. At one selected home per pentagon, before publication, turn the two neighbouring polarizers into a real column of twelve contrasts. Send it around the same five contacts. At each crossing change to the receiving chart and apply one pulse at the direction of an earlier command. Read the resulting column with two polarizers and fresh sign comparisons. Both authors publish the resulting fifth word.

The [actuator](drive.py) uses the same matrices in the vote and the circulating memory. The [proof](BRIDGE.md) gives the equivalent complex evolution and two gaps of ratio $\phi$. No eigenvalue is given to the circuit. That equivalence establishes a reversible action on this memory. It supplies neither an ambient field nor the choice of a proper clock. The auxiliary memory, its encoding, the marked reader, the stop after a booked number of returns and the real control of the filters are part of the apparatus. It is an experiment on a changed law. The proof about the [original information minimum](../return_vote/A3.md) does not transfer to its fifth word.

## 2a · Observer measurements

At corner 6 home 3 on 20 homes, or home 13 on 80, reads (6,0) and (6,3) on its first addition. The direction at (6,0) drives the turn. The next addition gives the two filter inputs at (6,9) and (6,4). The third gives the target at (6,10). Use each of the twelve selected corners once per setting and booking. Conditional on the preparation, the [reader](read.py) scores the target under every whole count from 0 to 100. The estimator receives the table of measured directions without the count label. Its best choice and retained set come from this table alone.

| Homes | Booked returns | Answers | Retained counts | Nearest competitor | Log advantage | Log product against common rotations |
|---:|---:|---:|---|---:|---:|---:|
| 20 | 0 | 24,576 | 0 | 1 | 60.09 | 0 |
| 20 | 19 | 24,576 | 19 | 18 | 39.75 | 625.84 |
| 20 | 55 | 24,576 | 55 | 54 | 57.04 | 619.46 |
| 80 | 0 | 6,144 | **0 and 1** | 1 | 10.95 | 0 |
| 80 | 19 | 6,144 | 19 | 18 | 14.34 | 167.41 |
| 80 | 55 | 6,144 | 55 | 54 | 15.30 | 150.62 |

Each setting is a separate estimate. The grid retains alternatives within a likelihood factor of 100,000 of the winner. For a fixed true member and any one competing forecast, the mean likelihood ratio in its favour against the truth is at most one. A union bound over 100 competitors gives at most 0.001 probability of losing that true member per panel. The conditional inputs covered 1,581 distinct ordered triples on 20 homes and 1,455 on 80. The held third addition had no forbidden outcomes. All 72 count discrepancies were inside the planned simultaneous Bernstein bounds. The counts, predictions and limits are in the [receipts](measured.json). These uncertainty statements assume independent ideal trials within one panel and the specified calibration. There is no claim of independence between settings sharing a booking.

### Why ordinary rotation fails here

An ordinary rotation of both polarizers together preserves the length $L$ of the spin vector of the represented pure ray. Even a mixture of such rotations cannot exceed $L$ in any direction of the mean spin. For any real unit vector $a$ the weight of the ray along $a$ is at most $(1+\sqrt{1-L^2})/2$, the larger eigenvalue of the real part from the [inverse calculation](BRIDGE.md). The bound remains true under mixing. The two bounds catch opposite changes of $L$.

For a signed answer $x$, the spin along $a$ has unbiased score $2a\cdot x$. The real weight has score $2-5(a\cdot x)^2$. These follow from the port moments. Choose the observable and its direction from the preparation and the proposed prediction alone. Subtract the applicable bound to obtain $Y$. Under the rotation alternative each factor $1+\lambda Y$ in the [plan](PLAN.md) is nonnegative with conditional expectation at most one. The probability of a product above 1,000 is at most 0.001 under that alternative for each specified panel. The active panels pass separately. The stopped controls have unit product. This excludes even input-dependent random common rotations with the same reader. Other changes to two separately driven polarizers are still possible.

## 1 · Substrate

The [Python generator](run.py) uses the full repair including retries, both author measurements and all final deliveries, starting from the screen and service in 3341aed7f with the changes described above. No Collider data enter these tests. The 2,048 bookings from 23230001 on 20 homes and the 512 from 23233001 on 80 each have three settings. Every settlement agrees under reverse processing. All first four paired words agree across settings. The inherited pentagons use the same addresses on the larger screen. Hexagons retain their vote with the new coefficient.

| Homes | SHA-256 of manifest of uncompressed three-setting books |
|---:|---|
| 20 | `918c5cce2eba6a61ab35cf9075404dc1a9a8dc05ab0ec630d1ddb48b89109159` |
| 80 | `09e7cbc415a6688196cadefc83e19b4700f62dec7b3519a559f2cc9f16bbceef` |

The [calibration](drive.py) checks 4,056 bins with 256-bit ball arithmetic. Each is more than 0.1009 gain units from the closer rounding boundary. All 24 signed commands are distinct and all 60 chart changes preserve the measured words, including at the silent hold. The memory uses the unrounded real pulse, with sign tests that fail on insufficient precision. Rounded columns alone would require a new error analysis.

## 2b · Shared events

Observer 0 checks the same words after delivery. The [second reader](audit.py) decodes its final book, aligns the driven port to port 0 and orders the two filter inputs before inspecting the final direction. The [reduced counts](counts.json) give the two port indices followed by all twelve counts. Direct powers of the real angular actuator give the same grid decisions as the complex prediction. This tests the shared content. An extra wait with no command would leave every prediction unchanged. A source comparison or free-motion measurement would need an independent way to detect such waits.

## Replay

From the repository root with model requirements installed use a fresh writable RUN directory.

~~~sh
m=model.candidate_laws.return_chord
python -B -m "$m.exact"
python -B -m "$m.drive"
python -B -m "$m.run" "$RUN" --workers 4
python -B -m "$m.read" "$RUN"
python -B -m "$m.audit" "$RUN"
python -B -m pytest -q model/candidate_laws/return_chord
~~~
