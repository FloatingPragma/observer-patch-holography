# The work shortage moves while the initial signed reading stays at A

On a Level 202 route with three signed stops, the entire one-unit work deficit moves to A, B, C and D at successive clearances. At each stop, the **same named task** costs two grants in the shortage history and one in the reference history. The current station's measured signed difference is **+1, −1, +1, +1**. Combining that station with its three neighbours gives **+1, 0, 0, 0**. A retains its original +1 at every cut, even when the deficit is at D. [Plan](PLAN.md) · [Bilateral books](books.json.gz) · [Previous vacancy and positive-pulse controls](../README.md)

## 1, 2a and 2b · What each detector receives

In the reference opening B, C and D are vacant. The shortage opening also has A vacant. Three separately funded donors in the same order each pay their stop. Ordinary service clears each pulse. Compare shortage minus reference throughout. At each retained cut, disposable copies measure eight local task prices and all 85 reporters' paid door choices. The ternary inventory combines the stock reading and the calibrated ready-door contribution. A second calculation propagates the sign using the scientific tickets at both ends of every contact. The two calculations agree station by station at every cut. [Calibration](../../CLASSIFICATION.md) · [Independent reader](read.py)

| Work deficit at clearance | Local sign | Outside that station | Station plus three neighbours | Outside that region |
|---|---:|---:|---:|---:|
| A = 33358336, before pulses | +1 | 0 | +1 | 0 |
| B = 33360896, after pulse 1 | −1 | −1 | 0 | +1 |
| C = 32676864, after pulse 2 | +1 | 0 | 0 | +1 |
| D = 32670726, after pulse 3 | +1 | 0 | 0 | +1 |

All entries are residues modulo three. For example, −1 at B and −1 outside B sum to +1. The full distribution supplies more information than the totals. Pulse 1 adds +1 at 33363969 and −1 at B to the original +1 at A. Pulse 2 adds −1 at 32674305 and +1 at C. Pulse 3 adds −1 at 32670721 and +1 at D. Each added pair sums to zero. Differences at the earlier sites persist. The intervening stations have zero stock coefficient. Their signed differences come from their witnessed ready doors. In particular, a local +1 equal to the global +1 at C or D is insufficient evidence that the original charge has travelled there.

**How far can that local region extend?** B, C and D are each exactly two physical contacts from the original A. The forward itinerary is longer because it goes around the hexagon. At each moving stop its one-contact neighbourhood is therefore the largest complete contact ball that excludes A. The two-contact balls contain ten stations each and measure **+1, +1, 0, −1** at A, B, C and D respectively. Each includes A and excludes the compensating spectator. Neither a fixed central-site reading nor the largest ball still isolated from A gives a common nonzero reading at all three moving stops. A different geometry could test a larger isolated region. These data leave other spatial supports and other physical meters open.

**A second observer can test each stop.** From an independent copy a working donor sends one grant-funded payment to the current stop. At A, B and C these are copies of the next scientific pulse, from 33358343, 33360903 and 32676871 respectively. D is tested by fresh donor 32670723, which made no scientific payment. In the shortage history each stop absorbs its pulse. In the reference history each immediately pays the same witness that confirmed its price test. D returns the payment to 32670723. B, C and D receive the probe on their local credit one in the shortage history and two in the reference. The absorption response is the same for either local sign.

When the reference has a compensating vacancy at distant 32674318, total initial work is equal across arms. The spectator contributes −1 throughout and brings the global signed contrast to zero. It lies outside every reported one-contact region. All four local work and signed readings, the one-contact totals and the pulse responses persist. The signed difference here is the fixed native ternary assay. This comparison tests whether that reading follows this particular work disturbance under the three paid pulses. An electric-field interaction on a travelling charged excitation remains to be established.

Run `python3 -IBS read.py` for the independent scorer and `python3 -IB acquire.py` for native reacquisition. The eight histories cross the two openings, two spectator controls and two receipt priorities. Each yields four independently assayed cuts. Collars of widths five and nine give identical records on the prepared, otherwise parked complete Level 202 opening.
