# Tagged requests and echoes on the level-202 center clock

Two reciprocal gateways on the registered level-202 Mamenas–Visser preparation carry an identified request and reply at durations **19.247336170509** and **38.494672341018** in the center's material reference visits. The short and long intervals have exactly doubled counts in every angle class. They use the same launch and two separately replayed return schedules. Each echo identifies one neighboring observer event within its interval. The source-local writes and ordinary booking calendar constrain the two-way aperture to the center and three immediate neighbors, even allowing endpoint writes that change a sector. [Replay and source bindings](replay.py) · [Receipt](result.json)

## Launch, peer commitment and return

Condition on the registered formation seed and center preparation. A replay of a closed 14-owner material region reproduces all 4,620 center sign banks and 3,360 center detector bits through sweep 140. Each omitted boundary gateway is antipodal and every booked turn there is the identity in both sectors. The run receipt, center export and center clock share one source-array fingerprint. The dates are cut positions in that history. The center's clock reads the sum of internal port-0 turn angles in units of its full reference turn. [Run receipt](../../../row_11/large_slice/aws_1000_sweep_run.json) · [Native center clock](../../../../../../experiments/mamenas_visser_formation/LSS202.md#read-the-center-on-its-material-clock)

The center initiates the request on a specified gateway immediately after the internal bookings of sweep 130. Its marked request uses the native waiting ray. The aligned-request control instead prepares a ray matching the peer's waiting stock, giving an all-positive bank. Each peer reads its copy of the gateway sign bank. On the short arm the peer commits that received bank after its internal bookings of sweep 133. On the long arm it commits after those of sweep 135. The origin clock reads 10.865016624703 and 19.247336170509 visits after launch at the corresponding calendar cuts. The first reading is 1.241348539448 visits past the half-duration. The second is the exact half-duration.

At the return appointment, after the internal bookings of sweep 135 or 140, the peer uses the committed local record to select its reply. It prepares a ray orthogonal to the calibrated center waiting ray if the request bank contains a negative sign. The withheld-reply arm instead prepares the calibrated parallel ray with the same launch and appointments. Each observer reads its copy of the return bank at the shared gateway. The center reply detector accepts a negative sign. In the ideal eight-shot instrument, the parallel ray gives probability zero for a negative and the orthogonal reply gives probability one half per shot. An all-positive orthogonal bank is possible and would erase the reply. The addressed draw, waiting references and local responder intervention are supplied by the protocol. [Native first-contact readout](../../../../../../experiments/mamenas_visser_formation/center_front.py) · [Replay of the local interventions](replay.py)

| Center and peer ports | Peer owner offset | Request bank | (T) echo bank | (2T) echo bank |
| --- | ---: | ---: | ---: | ---: |
| 1 ↔ 2 | −5 | 15 | 143 | 153 |
| 3 ↔ 0 | +1 | 63 | 149 | 17 |

Each withheld return bank equals zero. Each aligned request and its returned bank equal zero. Both echo arms and their withheld-reply controls reproduce the center's internal banks and terminal detectors on every sweep. They match the center's pre-gateway material within (3	imes10^{-13}) in each component, and the exact antipodal identity ensures independence from the paired reply preparation. The peer's midpoint read commits its recorded request bank without acting on the material. The outgoing aligned-request control changes the center's local preparation and has its own waiting calibrations and resulting durations. The antipodal booking posts the reply at both ends while its turn is the identity. The observed duration includes a scheduled wait at the peer. These are single addressed replays that condition on the given draws and report outcomes by owner and booking. [Recorded banks, durations and clock endpoints](result.json)

## Bounds on the reachable aperture

The center's active port-10 gateway faces peer port 8 in the opposite sector. With fixed sector words, the comparison is fair for every center polarization, and the peer receives the same turn under coupled draws. The other two gateways have zero turn. Thus the center can modify a direct peer's public gateway bank while leaving every exterior material stock invariant. An exterior observer can pass that public bank further by acting on it. Such action defines a relay service and is supplied only at the addressed responder in the echo experiment.

Allow a center-only write to change sector labels. The only way for its effect to reach material in another owner is through port 10 to owner offset −12. The union of the center and that peer has only antipodal boundary gateways. Therefore the possible outward record sites are this pair and their incident neighbors, with offsets `−333, −12, −11, −5, 0, +1`. An incoming reply can affect a center reading only by affecting the center or one endpoint of its three external sign banks. The native material components of those four owners contain offsets `−12, −5, −3, −1, 0, +1`. Equality of materials on an active component is preserved by every booking whose inputs and draws agree, and no exterior material can enter across a zero-turn seam. Hence the two owner lists intersect at `−12, −5, 0, +1`, all within one hop. This bound permits arbitrary source-local sector substitutions and replies on a single addressed owner, with a passive exterior of the same independent-stock calendar. It constrains two-way dependence for all finite waits on that continuation. [Finite service induction](../../native_signal/SignalAndCollar.lean#L48) · [Certified sphere gateways](../level202_gateway/README.md) · [Computed owner lists](result.json)

The local sector-change control also compares two source preparations at center port 10. Setting its sector to match the enrolled peer permits a controlled change of that peer's received gateway bank, from 0 to 84. Under that specific launch there are no differences in the 132 distance-two detector words and 2,178 distance-two sign banks from the launch through the last return window. The bound for all finite waits uses the geometry of the native material components. The replay measures a finite response in the supplied arms. [Controlled sector change](result.json)

The two demonstrated directions supply tagged events and time intervals for a proper-area test on the same preparation. A maximal round waist requires an independently calibrated transverse geometry on the diamond. The gateway tags measure reach and the signed booking record. [Diamond area inference](../horizon_readback/README.md#from-causal-sets-to-the-centers-diamond)

## Reproduce

From RER, pass the LSS202 center export directory and the registered formation protocol. The default compares the replay byte for byte with the saved receipt.

```sh
review=model/candidate_laws/mamenas_visser/openwave/submission_readiness
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m \
  model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.horizon_diamond_transport.replay \
  "$review/new_material/archive_data" \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```
