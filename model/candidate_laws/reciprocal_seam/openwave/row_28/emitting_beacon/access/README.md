# How fast does observer 0’s accessible record grow?

**On the complete Level 1 sphere, observer 0's reach advances by
one enrolled hop per Planck time until its book fills.** Use the
agreed calibration of one Planck time per committed update of this
observer's book. It starts with its own record and reaches all 80
owners after 11 Planck times. It gains **79/11 ≈ 7.18 new origins per
Planck time** on average, with a peak of 12 at versions 7 and 8.
Several reports can enter a single update. Raw versions remain
separately recorded, and versions label the elapsed Planck times
on this observer's clock:

| Local version | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Known origins | 1 | 4 | 8 | 13 | 21 | 30 | 39 | 51 | 63 | 73 | 78 | 80 |
| New origins | 1 | 3 | 4 | 5 | 8 | 9 | 9 | 12 | 12 | 10 | 5 | 2 |

Version 0 names the home reading only, not a universal starting
time. At version 11 the final new origins are owners 52 and 56.
The first-known set saturates once the enrolled component has been
covered. Under the same preparation and without adding new input,
there are no more first-origin reports to acquire.

## Repeat on the other complete small spheres

| Level | Records known at closure | Planck times to last new record | Furthest enrolled hop | Mean new records per Planck time |
| --- | ---: | ---: | ---: | ---: |
| 1 | 80 of 80 | 11 | 11 | 7.18 |
| 2 | 317 of 320 | 24 | 24 | 13.17 |
| 3 | 1,278 of 1,280 | 48 | 48 | 26.60 |
| 4 | 5,113 of 5,120 | 95 | 95 | 53.81 |

In every case the first version of each known origin equals its
shortest enrolled-hop distance from observer 0. Likewise, each
reported load matches the origin's entry, and the named supplier
has that same record one version before observer 0. The checker
reads the archived first records first and then calculates the
shortest distances independently from the enrolled slots. Both
ends of every enrolled link are checked against the active signed
electric archive. All manifest and journal file identities appear
in the receipt. [Full sampled histories and input digests](observer-reach.json)

The finite bookkeeping explanation is that the next productive
journal takes the union of every participating neighbour's prior
book with the current home book. Starting from the home entry,
one step adds exactly the next available enrolled-hop layer.
Induction yields the closed hop ball at each local version.
This argument describes what observer 0 can know, even on fixed
wiring, and does not assume an expanding container.

**Units.** This is an access rate, not recession. The active archive
supplies the raw committed versions and shortest enrolled hops. The
stipulated local clock converts the versions to Planck times. The
archive supplies no proper length per hop, so this is not a speed in
metres per second or a Hubble rate. The clock origin belongs to
observer 0 alone. The calibration here does not date a separately
booked field sample or an individual copied report.

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.access.observer_reach --verify
```
