# Native emission and cold collection on the level-202 slice

Two simulated observer stations agreed on **283,118 source preparations recovered at a previously cold remote collector**. The agreement covered both native excitation lines and their two phase quadratures. Independent local clocks resolved those lines at distinct positive increments, approximately **0.88044 and 1.76087 radians per book**. Each increment supports one line on this instrument. The joint transport therefore delivers a coherent pair of excitation lines. The same-frequency polarization premise of the photon experiment remains open. [Raw observer records](records.json.gz) · [Executable](measure.py)

## What the observers prepared and compared

The experiment used every route on the archived native level-202 trajectory with a first-triplet emitter, a certified port-1 to port-2 gateway and a first-triplet collector. Ten routes qualified among the 409 sampled owners. Each route used two native comparisons inside distinct blocks, at ports 0–1 and 2–3, with a third comparison across the certified antipodal seam at ports 1–2. The executable replays the 48 public booking banks to recover the held preparations and verifies both final addressed detector bits at each of the 40 sites. [Level-202 trajectory](../../row_11/long_slice/README.md) · [Prior coherent reach test](../level202_reach/README.md)

Four local heralds select the donor preparation and the three ground preparations. The first comparison registers the donor in its ground line and its neighboring outlet in the positive two-line space while leaving the rung unresolved. After the seam and collector bookings, the remote terminal analyzer registers the relay in its ground line and the initially cold collector in the positive space. The recorded signs of the source and receiver bookings choose the orientation of the remote phase references. These are local analyzer settings, with no interim gateway arrival measurement or physical correction during transit. The source energy calibration is the native decay instrument on ports 0–1. [Native source decay](../../row_09/physical_decay/README.md) · [Clock references](../../row_09/native_energy_transfer/README.md)

The Z cohorts resolve the two excitation lines. The X and Y cohorts compare their real and imaginary relative phases. Each axis uses its own cohort for each initial sign, route and observer bank. The receipt keeps the original start counts, all sixteen local herald patterns, both source refusal counts, and every retained booking sign and terminal outcome. The joint arm started with 251,658,240 trials across the ten routes and two banks. It registered 2,267,296 four-herald preparations, 1,133,759 source refusals and 1,133,537 emitted events.

| Observer instrument | Line agreement, other | Real phase agreement, other | Imaginary phase agreement, other |
|---|---:|---:|---:|
| Joint transport with signed analyzer | 94,622 / 0 | 93,998 / 0 | 94,498 / 0 |
| Joint transport with fixed analyzer | 94,318 / 0 | 86,200 / 8,469 | 85,679 / 8,461 |
| Source line copied before transport | 94,389 / 0 | 47,573 / 47,480 | 47,185 / 47,037 |
| Separately delivered gateway comparison | 0 / 0 | 0 / 0 | 0 / 0 |
| Collector comparison parked | 0 / 0 | 0 / 0 | 0 / 0 |
| Ground donor | 0 / 0 | 0 / 0 | 0 / 0 |

## Finite implication and scope

For the positive part of an admitted source preparation, each retained SWAP sign supplies a factor of magnitude 1/2 to the alternative that leaves an incoming port cold and advances the excitation. The antipodal gateway contributes an identity local turn. The minus-book turn at the collector is the inverse of the one at the emitter. The port antipodes $D_2=-D_1$ and $D_3=-D_0$ reverse the endpoint midpoint and the commutator in the native generator. All endpoint turns preserve the ground reference and each of the two excitation lines. Thus, in each three-sign branch, the final collector comparison recovers the initially prepared line or quadrature in the corresponding signed reference. The accepted collector branch has probability 1/64 for each three-sign word and 1/8 in total, conditional on all four intended preparations. Copying the emission line removes the phase comparison premise while preserving these collection probabilities. The executable verifies the outcome weights on the four-site tensor and compares the sampled records with the retained receipt. [Executable](measure.py) · [Raw observer records](records.json.gz)

The source and collector separately read both transitions against the ground reference using two Ramsey quadratures at each observer bank. The outward-rounded simultaneous 99% intervals across all stations and endpoints fit within [0.87640, 0.88423] for the first gap and [1.75688, 1.76498] for the second. The polarity of the collector reference reverses with its native inverse turn. With that convention the same registered transition is compared at the emitting and receiving ends, and the two gaps remain separated by at least 0.87265 radians per book in these records. Each fixed positive line in the probed triplet has rank one. A linear dispersion claim would require an additional momentum and frequency comparison along with the same-frequency transverse polarization premise. These records establish emission, coherent joint transport and cold absorption for this finite slice instrument. [Executable clock analysis](measure.py) · [Photon composition theorem](../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

## Replay

From the root of `reverse-engineering-reality`, with the original formation protocol available:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.emission_reception.measure \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```

Replay verifies the decompressed JSON byte for byte. The receipt includes the protocol and trajectory SHA-256 digests.
