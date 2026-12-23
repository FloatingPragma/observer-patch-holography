# A different question before the fifth word

**2a · Observer measurements.** In [Return Vote](../return_vote/QUANTUM.md) the third word alone cannot perfectly distinguish two preparations. In Return Probe the chosen home gets the right answer on all **99** instances of those two inputs. The [calculation](PLAN.md) explains the exact separation in the ideal experiment. A simpler detector also passes that one test. Only the wider set of preparations distinguishes them. The final law remains open.

**1 · Substrate.** The [512 bookings](panel.py) from 23125001 through 23125512 each use a fresh 20-home sphere per arm, the actual vote and local exposure, both authors and all deliveries. The precommit instrument changes the final comparison at each of the twelve pentagons for one addressed home. The other four words there are identical across the three arms. Reversing processing order preserves votes and all records. The manifest of uncompressed records has SHA-256 `1b24a1e829b43b94ddaeeb6f0b1653ff93864e69ef98a6f9d13b904208546f22`. This pilot uses the Python law. It makes no claim about Collider records.

## What the chosen home can read

At corner 6 home 3 receives the two addresses (6,9) and (6,4) in the second addition. Its third contains (6,10). Use [the same wiring rule](hardware.py) for the other eleven corners, selecting their least numbered home. The [reader](read.py) checks preparation on the first two additions and scores only the new detector word. The outcome alphabet is three calibrated commands. Multiple copies of a word in the final books count once.

| Detector | Wrong on 74 parallel preparations | Wrong on 25 opposite preparations |
|---|---:|---:|
| Ordinary, optimal equal-prior decision | 8 | 8 |
| New comparison with half turn | 0 | 0 |
| New comparison without half turn | 0 | 0 |

Each panel has 6,144 outcomes covering 144 ordered input pairs, with 18 to 82 trials per pair. All scored events had positive probability under their assigned conditional forecasts. Among the changed readings **251** have zero probability without the turn. On the control the reverse log likelihood ratio is 890.41. Both exceed the planned likelihood factor of 1,000. The comparisons use separate arms. No independence between arms is assumed.

These [counts](measured.json) test the implementation at one axis. Sampling uncertainty remains even with no observed errors. The analytic result for every input and axis follows from the projected crossing identity. The independent matrix check covers 1,728 settings. Processing a public record alone still has the original error bound. Supplying this detector changes which public record is written.

## Replay

~~~sh
p=model.candidate_laws.return_probe
python -B -m "$p.panel" "$RUN"
python -B -m "$p.read" "$RUN"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/return_probe
~~~

Use a fresh RUN directory. The reader verifies hashes, opens the journals and derives the answers from the two calibrated actuator columns. It does not use either author's private vote trace.
