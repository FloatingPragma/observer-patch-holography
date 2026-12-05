# Two candidate geometries for the same Level 1 observer records

One stationary rank-three chart accounts for every held ordering on the
seven tested stations in observer 0's history and the history of its
neighbour 3. Another chart puts the stations in a plane and accounts
for those same records. They predict different ranges. The record
comparison constrains geometry without measuring a unique one.

## Choose the measurements before comparing geometry

On the complete `20261203-electric-seams-v1` Level 1 sphere, replay all
978 archived journal events with the literal asynchronous kernel. Name
events by owner and local version. A previous home snapshot and a
supplier of a new report give the credited links. The replay checks the
exact archive manifest and journal identities and reproduces each
credited parent. Compare transitive links between the selected events,
not just the immediate edges.

Use observer 0's own home event and its local version-five event as
the interval tips. This fixes 21 events on owners 0, 1, 3, 4, 7, 8 and
16 for the initial placement. On the agreed observer 0 clock, its five
committed updates take five Planck times. The candidate charts put
all seven stations at rest in one flat chart and use their local
version numbers as chart times in units of one Planck time. The equal
time assignment for the other observers is only a model hypothesis.
Neither the common chart origin nor stationarity is an archive reading.

Two explicit placements, one planar and one with three independent
spatial rays, fit all 210 initial pairs. The executable checks every
Lorentzian sign with integers in chart units. In these placements no
resolved pair is null. The choices are given in the replay, and no
metric parameter is read from a later event.
[Initial events and exact comparison receipts](placement.json)

## Freeze the placements and extend the scope

For a holdout keep the same seven named owners even as the interval
grows. At observer 0's version 11 there are 54 events on those owners,
out of the 120 events in its complete credited interval. Neighbour 3's
version-11 interval has 48 on the same owners, 44 shared with the
central interval. A comparison is counted as held when it uses at
least one event absent from the 21-event initial placement.

| Candidate | Held pairs matching observer 0 | Held pairs matching neighbour 3 |
| --- | ---: | ---: |
| Frozen planar placement | 1,212 / 1,221 | 999 / 1,008 |
| Frozen rank-three placement | 1,221 / 1,221 | 1,008 / 1,008 |
| Alternate planar placement, fitted after the holdout | 1,221 / 1,221 | 1,008 / 1,008 |

The first frozen planar mismatch in observer 0's growing interval
appears at its version seven. It puts owner 1's version two in the
timelike past of owner 7's version five, while the credited records
contain no path for that pair. The alternate planar solution uses
the later constraints and is **not** an independent forecast. Its
existence proves that the first planar miss does not exclude 2+1D
for these restricted records. It does not establish the dimension
of the rest of the sphere or the physical completeness of the links.

The frozen rank-three chart does not generalize to every neighbour
under the credited rule. Neighbour 16 already has three mismatches
in 55 held comparisons through its version five. One is owner 16's
version two to observer 0's version three, an enrolled consultation
without a credited new report. Counting every enrolled consultation
as a possible parent changes the order on the **same events** and
eliminates all three mismatches without changing any coordinate.
This wider control also eliminates the five later mismatches in
neighbour 4's interval on the same seven owners. It is not evidence
that an uncredited consultation is a physical light signal.

## What an independent range could distinguish

The two models that match both observer 0 and neighbour 3 still predict
different squared proper rest ranges.

| Squared range in $(ct_P)^2$ | Rank-three candidate | Alternate planar candidate |
| --- | ---: | ---: |
| Observer 0 to owner 4 | 0.8109 | 0.9613 |
| Owner 7 to owner 8 | 1.44 | 1.0282 |

For example, 0 and 4 can compare a qualified prompt range on their
enrolled link. Neither a local version difference nor a relay
turnaround is a proper range measurement. A reading independent
of the order-fit can distinguish these two predictions. It does not
need to choose among all metrics at once. On the candidate rest
chart the tetrahedron of owners 0, 3, 4 and 7 has spatial volume zero
or 0.0702 $(ct_P)^3$, respectively on the planar and rank-three
placements. This is only a candidate geometrical quantity. Neither
that spatial tetrahedron nor a causal interval's proper four-volume
was read from the archive.

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.candidate.replay --verify
```
