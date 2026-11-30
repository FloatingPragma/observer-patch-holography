# A level-202 sphere slice for charged-particle measurements

The simulator produced four level-202 slices from native addresses. Each reports the selected owner and its three gateway neighbors, with formation dynamics on **19 owners**. A separate calculation around only the selected owner reproduced its five record fields byte for byte. Both endpoints of all 12 included gateways agree on the reciprocal port labels and the four booking signs in each sweep. Expanding the first slice to two hops reports ten owners, computes formation on 31 and reproduces every overlapping record. The full sphere has \(20\cdot4^{202}\) owners. [Slice simulator](../../../../../experiments/mamenas_visser_formation/sphere_slice.py) · [Address windows, shared records and count banks](records.json.gz)

## The observation domain

Each external sweep pairs distinct ports. Its repeated visits act on the same two ports. A full record in an output region of radius \(r\) depends on the first internal sweep through radius \(r+2\) and gateway geometry through radius \(r+3\). The simulator follows the integer subdivision addresses and encloses the angular port assignments with the existing 1,152-bit interval geometry. A request with unresolved port choices exits with a recorded refusal. Address zero supplies a refusal control. Levels 0–14 retain the earlier generator and archive-compatible geometry path. [Formation record protocol](../../../../../experiments/mamenas_visser_formation/README.md) · [Interval geometry and reciprocity checks](../../gravity_geometry/row28_level/level202_gateway/README.md)

The level-202 formation uses `oph/mamenas-visser/formation-wide/v1`, a new reproducible address-keyed preparation. The input to SHA-256 is that domain string, a zero separator, the seed in eight bytes, the complete owner in 52 bytes and the tag in two bytes, all integer fields big-endian. The first eight digest bytes supply the word. The existing tag map, seed `2026112900 + level`, top-53-bit draw, and two-sweep schedule are used on this preparation. The original address arithmetic would repeat keys every \(2^{55}\) owners if applied to the full level-202 range. JSON writes cell and peer addresses in decimal strings to preserve all address bits.

Four fixed windows of 8,192 addresses, one in each of root faces 1, 7, 13 and 18, contain 19, 37, 30 and 27 singly marked source words. The first singleton in each window was enrolled using only the sector word. The four gateway checks passed and all four donors proceeded to both instruments. The counts describe these four windows and that declared draw scheme.

## What the two stations read

| Shared observer comparison | Level-202 result |
| --- | --- |
| Retained contact signs joined to charge arrival on the native face | All four donors resolve an orbital-dependent transfer at a new port. The smallest simultaneous lower bound on the selected detector contrast is 0.09869 percentage points. |
| Active arm with a calibrated work store | 9,059 observed transfers with a lower charged rung and two independently excited neutral collectors on the same event. |
| Idle control with the turns parked | Zero such events on the same nominated donors. |
| Energy requirement for the active events | The common rung calibration gives a 99% lower work bound of 1.084378 radians per tick. |

The first instrument enumerates all five incident faces and all six three-contact orders per donor. Two separately seeded simulated stations read the selected sign-and-arrival event on the actual preparation and the calibrated references. The original location and all sign words remain in the count banks. The second instrument uses the lexicographically first incident face, with two supplied clear ground references, the previously defined common clock and the work-store extension. A Fourier check ties the work bin to the same collected-rung and transfer record. [Native face readout](../native_face_census/README.md) · [Work and collector meters](../two_collector_work/README.md)

This pilot establishes that the larger carrier can supply local lepton-experiment inputs and reproduce the specified observer measurements. A triple identification still requires independent charged rest-energy and recoil comparisons, and a lower-gap native neutral product on the same clock whose excitation and current are recorded with the right charged daughter and no supplied work. Each proposed continuation has its own backwards dependency region. A continuous flight requires a bound on the influence of omitted contacts. The formation radius bound by itself covers the registered two sweeps.

Run from the RER root. The pilot replays and checks the deposited observer banks. The slice command reads the protocol and computes the connected region at the first donor address.

```sh
DATA='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.level202_slice.measure "$DATA/protocol.json"
RECORDS=model/candidate_laws/mamenas_visser/openwave/row_11/level202_slice/records.json.gz
OWNER=$(gzip -dc "$RECORDS" | jq -r '.windows[0].source')
.venv/bin/python -m model.experiments.mamenas_visser_formation.sphere_slice \
  "$DATA/protocol.json" 202 "$OWNER" --radius 1
```
