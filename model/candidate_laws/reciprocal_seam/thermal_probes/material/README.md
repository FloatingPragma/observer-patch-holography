# How far does a sharp material change travel?

Prepare one initially single station with a vacancy or double. The sham retains the original single. Each trial changes the net initial sharp load by one unit, with the enrollment, service order and all other initial loads fixed. This is a preparation setting of the registered simulator. We repeated it separately at every originally single station in a radius-64 neighbourhood around Level 13 observer 0 and the Level 202 central observer. The latter neighbourhood and every station reached in the trace were certified inside the slice. The treated readings are new paired replays on the recorded preparations. A dilute control prepares every station single, preserving the same enrollments and order. [Recorded inputs and response counts](results.json)

| | Level 13 | Level 202 safe interior |
|---|---:|---:|
| Sources × two signed preparations | 3,730 × 2 | 4,509 × 2 |
| Terminal difference one or more enrolled seams away | 2,264 / 7,460 (30.35%) | 2,682 / 9,018 (29.74%) |
| Terminal difference at least two seams away | 272 | 308 |
| Of those, confirmed by another joint reading at the final station | 164 | 164 |
| Greatest terminal distance recorded in this sample | 4 | 4 |
| Terminal difference away from the source in the dilute control | 0 / 7,460 | 0 / 9,018 |

For example, a Level 202 vacancy preparation at key offset 1,597,171,854 changed which pairs repaired at four successive enrolled crossings. Station 1,597,172,612 finally read a vacancy at its next comparison with 1,597,172,615. The sham gave a single on the same comparison. The change reaches that station through material encounters before it reads its own load again. A tagged report of the originating preparation travels separately in the versioned journal. [Four-contact witness with both arms](results.json)

## Exact finite comparison

The only sharp repair turns a directly enrolled (0,2) or (2,0) pair into (1,1). Suppose a trial and sham differ by one signed load at one station. On any encounter away from that station, they give identical readings. At an encounter with that station, checking the three allowed values of the peer shows that the signed difference either stays at the original endpoint or moves intact to the other endpoint. Total sharp load is conserved after preparation. Induction along the shared order of certified comparisons shows that the difference occupies exactly one terminal station. Hence even when the site of the difference changes, this single-source sharp observable cannot form a surrounding distribution of oppositely signed induced loads at settlement. The theorem concerns the sharp-load comparison. Electromagnetic charge and field require their own calibrated records. [Executable primary rule](../../coupled/coupled_run.cpp#L132) · [Paired measurement replay](switch.py)

The program replays each initially single source on the complete Level 2 and Level 3 carriers using the compiled native kernel. It compares every enrolled seam receipt and every terminal sharp load with the trajectory reconstructed from the sham records. Declined seam readings can register a change but cannot cause a sharp repair, and are excluded from this equivalence check. The terminal weak-Z pointer is also checked against its reciprocal receiving copy in each full-sphere control. The larger-level calculations use the validated finite rule with the actual original enrolled contacts. A new or cancelled weak booking changes which measurements are possible. A missing reading has no measured electric-charge value. [Kernel checks and retained versus added weak bookings](results.json)

The 446 Level 2 interventions and 1,838 Level 3 interventions yielded zero discrepancies with the compiled native endpoint measurements. Across the Level 3 comparisons, 50 weak-Z bookings appeared and four disappeared. In 11,024 comparisons retaining the same booking, its measured charge label stayed the same. These are repeated trials on one sphere preparation. They show a route by which changing material can affect access to a weak-charge measurement.

## Reproduction

From the RER checkout with the study package, run the command below. Use the public Level 13 material manifest and the five shards ending in 00000, 00064, 00128, 00192 and 00256. Supply the public radius-3,000 Level 202 material directory. The small-sphere data come from the pinned checkout. An optional `--table TABLES_BIN` supplies the existing verified detector table. Otherwise the replay generates it. [Archive downloads](https://floatingpragma.ai/experiments/lss202-files.html)

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.thermal_probes.material.switch LEVEL13_SHARDS LEVEL13_MANIFEST LEVEL202_MATERIAL --verify
~~~
## A four-preparation source on the complete Level 13 sphere

Stations **1014049 and 1014051** shared a quiet contact at registered rank 25. On the archived preparation each held a single formed on an earlier, distinct strict contact. We oriented the preparations on 1002002–1002014 and 1014048–1014240 separately, preserving total sharp inventory. The source neighbours and both meter stations have reciprocal endpoint copies in one authenticated Level 13 shard. [All four local records](level13-source.json)

| Source orientations | Meter release loads | Changed contact pairs on sphere | Changed terminal loads on sphere |
|---|---|---:|---:|
| 00 | 0, 0 | 13 | 4 |
| 01 | 0, 1 | 7 | 2 |
| 10 | 1, 0 | 7 | 2 |
| 11 (archived preparation) | 1, 1 | 0 | 0 |

The replay follows every changed input through later offers in native ballot order. The certificate checks both endpoint copies and reconstructs each visited owner's complete sharp history. An untouched offer with unchanged inputs gives the archived outputs, so a difference can leave the visited set only at an offer from a changed stock. Those offers are all visited until the stocks coincide or the remaining differences reach release. Each of the four original arms consumed only 12–14 certified owner rows. This argument concerns sharp material under the fixed ballots and wiring. On a withheld link the remaining offers retain their relative order; their original numerical ranks cannot date new measurements.

Seven previously booked survey hands retained their grants, native exposure commands and quadrature words on every arm and in both withheld-link controls. This check uses the actual lower-address reservation rule, terminal stock origin, immutable chart and trial, and each parent family's reciprocal offers. The readouts measure the terminal clock instrument. The separate source-strain survey tests optical geometry and proper calibration. [Level 13 ranging study](../../openwave/row_26/level13_strain_ranging.py) · [Exact material and hand replay](level13_source.py)

From the RER checkout run `python3 -B -m model.candidate_laws.reciprocal_seam.thermal_probes.material.level13_source CACHE --verify`. Put the [material manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/manifest.json) and [shard 00000](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/records/00000.jlh) in `CACHE`. The v3 identity receipt authenticates its use on the complete sphere. The replay compares four independent full native 80-observer preparations on all 240 contact endpoint words per arm and checks 56 hand grants. With `--native-gate-table PATH` it also reruns the production C++ 320-observer withheld-link control and compares all 960 endpoint words, 320 terminal loads and 55 previously booked hands.
