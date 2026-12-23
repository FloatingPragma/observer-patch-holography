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

## A test of transverse sensitivity

The [general calculation](BALANCE.md) uses two changes to the first question. One filter compares against a variable offset. The circuit also admits a real stretch and reflection of the incoming probe. With these controls, two balance equations for the possible settings give the same acceptance normalization for any preparation. The ideal real settings admit a joint question for every compatible effect pair on the symmetric three-dimensional space. This is a result for the specified detector, including those extra controls.

The [intermediate bias test](biased.py) uses 512 fresh bookings from 23126001 through 23126512. The manifest SHA-256 is `211f834c274ae91d048aee14561be34d7730be7308623044fa9827f52f14fc19`. All 6,144 preparations agree across the three settled runs per booking, covering every pair 20 to 81 times. For parallel inputs each changed detector gave the three counts 67, 14 and 0, and for opposite inputs 0, 0 and 23. The two special inputs have the same probabilities across the change. The full [panels](intermediate.json) distinguish the transverse orientations. The log likelihood ratios in favour of the assigned setting are 1,803.68 and 1,762.48, each above the threshold $\log(1000)$. These test the two specific orientations against each other. They cannot exclude all other detectors. To replay, append `--biased` to both generation and reading commands with a fresh RUN directory.

### Removing the analogue threshold

The [binary version](SIGNS.md) accesses each prepared port through signs only. It steers probes to bracket each decision. Rerunning the last two settings in both orders gave the same complete deliveries on all 1,024 settlements. Compare the two detectors with `python -B -m model.candidate_laws.return_probe.binary "$RUN"` after generating the intermediate-bias panel. This removes the analogue output requirement while retaining the extra control of probe directions.

### What the handover between two questions preserves

The [memory test](MEMORY.md) sends the sign of a first, coarse answer and the port of a second, finer one in a single agreed word. The first detector joins two alternatives. Both the [real balancing rule](memory.py) and a reset to one of the poles repeat the coarse answer in every one of 6,144 trials. Changing the second axis tests information that the repeated bit alone misses. The two half turns here belong to the native rotation group.

The [receipts](sequential.json) cover 512 new bookings from 23127001 through 23127512. The manifest SHA-256 is `123aa5d0fbbfd20cd1b55a2c7a3db85ce7fd68cf130739f5ef74e370680b1069`. Each arm covers all 144 input pairs with 16 to 75 trials per pair. All first answers agree across arms and the first two additions agree with the ordinary run.

| Transverse comparison | Balancing against reset | Reset against balancing |
|---|---:|---:|
| All trials | 574.85 | 227 outcomes impossible under balancing |
| 444 preparations certain of the two-dimensional answer | 24.71 | 43.10 |

Finite entries are natural log likelihood ratios. The planned thresholds were 6.91 rounded upwards. No arm produced an event excluded by its own prediction. The 444 trials form a subset. The second test there checks the disturbance of certain inputs, including coherent combinations of both pole alternatives. A different measurement or access to private comparison bits would require a new check.

Generate a fresh panel with `python -B -m model.candidate_laws.return_probe.panel "$RUN" --memory`. Then use `python -B -m model.candidate_laws.return_probe.sequential "$RUN"`. The [reader](sequential.py) builds the two competing operations separately from the real detector and checks every paired word and trial.

### Extending the result to all public additions

The [complete-book calculation](RELEASE.md) finds a limitation of every one-vote test above. The two ordered inputs $(u,v)$ and $(v,u)$ predict the same symmetric detector probabilities. Their four-word preparations are publicly distinguishable. Thus the representation of one detector does not extend to its whole original book.

The [release variant](release.py) writes a complete fresh vote aligned to the answer, leaving the proposal history private. Observer 3 finds 368 matching neighbours among 2,078 positive results, 357 among 2,053 negative results and 365 among 2,013 zeros. The natural log likelihood ratios for the conditional vote against uniform independent neighbours are 92.60, 86.12 and 96.66. The [checks](release.json) give two-sided binomial probabilities 0.448, 0.703 and 0.213. All target words agree across the public and one-vote witness arms. The remaining words need not agree. The 512 bookings from 23128001 through 23128512 have manifest SHA-256 `77ef2e614c1ff81ec7fac395aeb3dc2d42ebb7d1f33f013f9f26263c252e05a4`.

Use `python -B -m model.candidate_laws.return_probe.panel "$RUN" --public` and `python -B -m model.candidate_laws.return_probe.publication "$RUN"` in a fresh directory. The receiver can test the first prediction with the public arm alone. The comparison with a one-vote replica checks the implementation.

### When is the memory fixed by the data?

The [finite selection theorem](SELECTION.md) starts with 144 ordered input pairs. If a positive follow-up with the measured branch weight respects equal input mixtures and leaves all twelve certain pairs alone, its output on this branch is fixed. The proof does not assume a completely positive extension. It also identifies a repair cost in the twelve direction frequencies and explains the weight five on the even part of their difference.

The [complete direction trial](selection.json) uses 512 fresh bookings from 23129001 through 23129512 with manifest SHA-256 `b254e0afdbfc0705d5078b8eb5e2a73330908753d0c929e456b6eeef33d4e909`. All 6,144 target answers in each public arm matched their corresponding one-vote witnesses. All 144 pairs occurred, with 15 to 77 examples. The log ratio for balancing against reset was 228.00 over the whole panel and 22.32 on the 394 certain inputs. Twelve responses from the reset arm were impossible under balancing. All twelve fell in that subset. Without them the log ratio for reset in the subset would be negative (−14.48). A detector noise floor could therefore matter to that comparison.

The [independent calculation](selection.py) also constructs two mixtures with matching premeasurement probabilities but a difference above 0.073 in one joint probability under a deliberately inconsistent update. This control passes the certain-input check. The analytic implication and the calculations on ideal tables are separate from what any one finite sample measures. The likelihood tests use the matched input witnesses. A single public recipient cannot read the private preparation.

Use `python -B -m model.candidate_laws.return_probe.panel "$RUN" --follow` and `python -B -m model.candidate_laws.return_probe.selection "$RUN"` in a fresh directory.

## Resolving two different gaps

With the ordinary detector, the [comparison with equal gaps](../return_vote/corner_spectrum/README.md) was inconclusive on both screens. The [new detector](sharp.py) uses the two first directions at the selected home to set a basis. It still interrogates the two neighbouring polarizers using sign comparisons. The [plan](SPECTRUM.md) fixes the panel and forecasts. This setting retains the earlier words. It has no privacy guarantee for the entire book.

For a check of the settings use $Y$ along $p-q$ and $Z$ along $p+q$ for unequal directions. In this basis the off-diagonal of the [two-dimensional block](../return_vote/corner_spectrum/DERIVATION.md) changes sign relative to using $X$ along $p-q$. Its high eigenray has Bloch components $(b,0,d)$ in the notation of the plan. The three filters test that ray, its orthogonal partner and the central ray. The [independent calculation](test_spectroscopy.py) compares the real comparison rates against direct diagonalization on every allowed pair and every finer preparation.

On 24,576 new 20-home bookings from 23200001 through 23224576, every one of the first four commands per corner matched the ordinary replica. The [reader](spectroscopy.py) uses only the first two for the forecast. At corner 6 home 3 reads the last command and observer 0 can check all five. Both processing orders agree. The manifest of uncompressed paired books has SHA-256 `6719302f57e7167cf45764daa552a6bbfcfffa86bdac8d958c21f1d4dce50737`.

| First pair | High | Middle | Low | Log advantage over equal spacing |
|---|---:|---:|---:|---:|
| Equal | 28,827 | 14,317 | 7,213 | −0.02 |
| Positive dot product, unequal | 96,705 | 52,215 | 30,036 | 16.66 |
| Negative dot product | 30,933 | 19,862 | 14,804 | 36.47 |

The [nine count checks](spectrum.json) have minimum two-sided exact binomial probability 0.274 to three decimals. For the competing weights $1,z,z^2$, the best $z$ matches the observed mean index on 0, 1, 2, capped at one. This follows by differentiation in $\log z$, with second derivative minus the index variance times the sample size. Both unequal pairs pass the planned threshold of $\log 1000$ against that whole family in this basis. The equal pair gives the expected tie. These comparisons concern the new device on these preparations. Different bases, other spectra and experimental errors could give different results. A population measurement does not establish a running clock.

To repeat, use a fresh directory with `python -B -m model.candidate_laws.return_probe.sharp "$RUN" --workers 4` and `python -B -m model.candidate_laws.return_probe.spectroscopy "$RUN"`.

## Replay

~~~sh
p=model.candidate_laws.return_probe
python -B -m "$p.panel" "$RUN"
python -B -m "$p.read" "$RUN"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/return_probe
~~~

Use a fresh RUN directory. The reader verifies hashes, opens the journals and derives the answers from the two calibrated actuator columns. It does not use either author's private vote trace.
