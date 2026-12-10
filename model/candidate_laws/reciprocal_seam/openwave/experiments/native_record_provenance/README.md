# Which primary repairs and field signals can observer 0 recover on Level 202?

Observer 0's origin catalogue retained the **initial** sharp load for all 194 reports received in versions 0–12. Nineteen of those origins changed load during primary repair. The two endpoints of the earliest such formation reported the change on their own seam. A separate pair of field receivers could distinguish the electric transfer on four of six strict seams in its chart. Two strict seams were completely invisible to that field instrument. [Readings](readings.json) · [Native windows](windows.json)

## What observer 0 receives

The simulations at radii 3,000 and 7,904 use the same native Level 202 addresses and seed 2026120202 on the common core. Their agreement checks storage and the larger boundary. It supplies one preparation. The two manifest SHA-256 digests are in the receipt. At radius 7,904 the digest is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. All addresses below are offsets from the shared native base in the windows file. [Release and inputs](../../../RUNS.md) · [Original observer receipt](../../../runs/level202-r7904/level202-central.json)

Observer 0, offset **1597151118**, begins with its own double load. Its first three neighbours' origin loads arrive at its next version. In the registered preparation each owner draws one of seven basis labels, with one vacancy, five single-stock labels and one double. The native journal validates the earliest mutually enrolled comparison against each origin's prepared load, then forwards that value. Each origin contributes once. Primary repair and the separately acquired terminal meters have their own records. [Initialization and primary comparison](../../../coupled/coupled_run.cpp) · [Journal producer](../../../level202_observer.cpp) · [Material schema](../../../coupled/row_schema.json)

| Load reported to observer 0 | Settled vacant | Settled single | Settled double |
| --- | ---: | ---: | ---: |
| Vacant | 13 | 10 | 0 |
| Single | 0 | 140 | 0 |
| Double | 0 | 9 | 22 |

Observer 0 received double from **1597151117** at version 2 and vacant from **1597151114** at version 3 through the same supplier slot. On their shared primary service those two origins recorded the incoming loads in opposite order, each settled to one, and each recorded the other as its strict partner. Their matched sharp electric comparison gave outward changes **+3 and −3 thirds of e**. The journal entries preserve both incoming loads. They cannot distinguish the two possible sharp electric outcomes of this formation. [Gateway and electric readout](../../../coupled/ELECTRIC_READERS.md)

Version 0 is observer 0's first home record. A delay before that record has no entry in this catalogue. Changing the epoch assigned to the versions preserves all supplier handoffs and load comparisons. Versions 1 through 7,904 count productive arrivals on this receiver, and the first reachable halo at version 7,905 ends certification. A cosmic age requires a clock calibration and a correspondence to the proposed earlier event. The source simulator also records conflict depth and execution wall time for their own purposes.

## Can a field receiver tell which repairs changed the electric reading?

The archived field experiment was run at **radius 3,000** on a radius-ten chart with an initially zero magnetic field, step 1/3 and exterior face currents closed. We compared its entire 166-owner ball with radius 7,904, including every ordered native port, reverse slot, enrollment, primary service and signed electric change. The declared 27 faces, 193 enrolled seams and both signed receiver locations therefore give the same finite field prediction when this apparatus is supplied on the larger slice. Its time series was separately acquired at radius 3,000. Field ticks and journal versions are different instruments. [Native field preparation](../../../face_history.py) · [Deposited field manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/face-field/manifest.json)

Six primary seams inside this chart recorded a strict double–vacancy formation on both ends. The two sharp joint outcomes on each allow zero outward change or the signed three-thirds change selected by the ordered incoming loads. We kept all 64 combinations as candidate inputs. Observer 0 receives the twelve original loads between versions 37 and 53. All 64 assignments give those same journal entries. The electric branch was the quantity to predict. The material and electric comparisons in this release use matched preparations. [Native sharp meter](../../../coupled/electric_run.cpp)

The field receivers are the seams **1597173408–1597173411** and **1597173328–1597173456**. Their opposite-end reports agree in sign-reversed pairs. We advanced the six possible individual transfers separately, using the exact second-order seam recurrence, then compared the resulting joint predictions with the deposited counters. For a tick numbered t the integer counters below have denominator 9 to the power t and unit e/3. [Decoder](measure.py) · [Archived counters](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/face-field/ticks.ndjson)

| Field tick | Compatible branch assignments | Reading at the two receivers |
| ---: | ---: | ---: |
| 0 and 1 | 64 | (0, 0) |
| 2 | 16 | (−3, 0) |
| 4 | 8 | (−1,581, 132) |
| 8 | 4 | (6,377,631, 1,181,364) |

Tick 2 resolves a transfer on seam **1597173417–1597173422** and a zero on **1597173584–1597173587**. Tick 4 resolves a transfer on **1597173462–1597173463**. Ticks 3 and 5–7 were withheld and returned the exact predicted pairs. At tick 8 the two still possible outcomes differ by 18/9⁸, approximately **4.18 × 10⁻⁷ thirds of e**, at the first receiver. The rational counter resolves the transfer on **1597173474–1597173486**. All four later held pairs through tick 12 then agree exactly. These were held out within an existing simulation archive. Each resolved branch agrees with the matched local primary electric meter. [Inference and held readings](readings.json)

The two remaining strict seams border zero enrolled faces. Each corresponding row of the face incidence matrix is zero. Changing their initial flux leaves every face circulation and each future reading on both receiving seams identical, by induction on the field step. Their local sharp meters resolve one zero and one nonzero change. In particular the concealed nonzero transfer is a positive control for the distant detector's blind spot. This establishes a signed primary field response and its exact visibility on the specified chart. A photon, a free electron, or another Standard Model species still requires a detector that distinguishes its defining properties. The primary archive has no spontaneous time sequence of individual photon counts.

## Replay

The default command checks the frozen observer windows detached from bulk storage. The second re-extracts the registered windows from both native archives. Its optional `--rehash-bulk` authenticates every used material array and each full version index before extracting the bounded windows. It always checks the run manifests, journal index metadata, field manifest and signed field archive. The matching nested radii use the same seed.

```sh
module=model.candidate_laws.reciprocal_seam.openwave.experiments.native_record_provenance.measure
python3 -B -W error -m "$module"
python3 -B -W error -m "$module" --archive '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations' --rehash-bulk
```

The prefix and field-station arrays in `windows.json` hold version, native offset, incoming slot (3 means home), reported load, prepared load, settled load and payload code. The field-edge rows hold both offsets, both slots, both incoming material receipt bytes and both signed primary changes. [Extractor](capture.py)
