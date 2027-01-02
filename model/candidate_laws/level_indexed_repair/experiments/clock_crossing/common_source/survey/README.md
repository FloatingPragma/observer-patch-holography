# Which returns can one static survey predict?

**Level-indexed repair v0.1 · Complete Level 0 · 1, 2a and 2b.** The final law remains open. Each of 38 stations reported one turn count on a combined purchase. With the known deposits and reciprocal door rule those counts identified all 54 working links. Before the next purchase this gave a forecast for the first reports out and back. The measured returns distinguish a network that relays marks from several interpretations as direct travel. They leave proper time, spatial dimension, gravity and rest energy open.

[Fourteen readers](RANK.md) test arbitrary increasing conversions of their group counts. [Two grant orders](../circulation/README.md) separate local payment memory from the reports that reveal who heard first.

## 1 · What the calibration identified

Start with placement 1 and four units per worker. Station $u$ means home $\lfloor u/2\rfloor$, lane $u\bmod 2$, for $0\le u<38$. Let the [law](../../../../SPEC.md) clear the whole sphere. At clearance give 6,480 units each to 21, 32 and 22 together and let the same bank clear again. A turn is one issue per door. Check equal door counts locally. The controller supplies the deposits, cuts and named roster. The inverse sees no addresses, neighbours, time readings, incoming counts or later purchases.

The [operator proof](OPERATOR.md) recovers the working contacts by balance and reciprocity. It predicts the later turn and credit totals, including the effect of supply at the six collector doors. All 38 totals of each kind matched on each of 24 pulse histories. The same inverse worked after relabelling. Changing any one reported turn total by one either way made the reader reject the data. Two separate purchases at 21 and 32 on the earlier design opening 63445 left at least two labelled charts tied. Interchanging 2 and 4 preserves those responses. This control gives no general lower bound on the number of sources needed.

## 2a · What the two counters measured

At $u$ let $r_u$ count working contacts. Use receipt $j r_u$ since the local cut for $j=1,2,3$. Take the first receipt at $v$ carrying at least that mark and the first receipt at $u$ reporting at least that receipt of $v$. Count issues at $u$ in between. Also count the change in group number there. A group consists of consecutive receipts separated from other groups by issues. A report can travel on many paths. Its first arrival identifies a delivered comparison.

Use seeds 63452 and 63453, each with ordinary and reversed intake priority. Uniform, compensated and thin pulses follow one another with clearance between them. The other doses start from the cleared calibration on separate branches. For each of the four settings there are 4,218 queries per pulse, three for every ordered pair. Let $d$ be the fewest inferred working links. $p$ indicates the extra grant per collector door beyond three per worker.

| Pulse | Grants in total | Measured turns in total | Queries with $3d$ issues per setting |
|---|---:|---:|---:|
| Uniform, twelve each | 456 | 4,384 | 4,218 |
| Compensated, $p=8$ | 162 | 1,400 | 4,218 |
| Thin, $p=0$ | 114 | 1,096 | 3,137 or 3,152 |
| $p=7$ | 156 | 1,362 | 4,209 |
| $p=6$ | 150 | 1,324 | 4,173 |

The [first plan](PLAN.md) used prior data to design the calibration. The [frozen forecast](WITHHELD.md) preceded the later pulses. Uniform and compensated supply give different turn fields. All 33,744 queries on these two pulses met the forecast for both arrival ranges, the closing credit, the group difference and the issue gap. The service rule under sufficient supply explains the timing. A field-dependent clock correction does not follow.

Compensated and thin supply have identical differences in turns between every pair. On 63452 with ordinary priority, 3's ninth credit reached 25 at its credit 13 on both purchases. The reply reached 3 at credit 19 with compensation and 22 without it. The issue gap changed from 12 to 15. Both stations' own grants stayed at three.

Every thin query returned. The following counts are hits out of 4,218 except for the last column, which counts failures of either the closing credit or the issue prediction. The [bounds](OPERATOR.md) derived after inspection guarantee 1,560 issue gaps regardless of initial hands or starting side. On 912 of those they guarantee the closing credit too. All held.

| Seed | Priority | Outward range | Return range | Closing credit | Issues | Joint failures |
|---|---|---:|---:|---:|---:|---:|
| 63452 | Ordinary | 3,755 | 3,414 | 2,840 | 3,137 | 1,789 |
| 63452 | Reversed | 3,846 | 3,571 | 2,840 | 3,137 | 1,789 |
| 63453 | Ordinary | 3,802 | 3,390 | 2,862 | 3,152 | 1,743 |
| 63453 | Reversed | 3,889 | 3,552 | 2,862 | 3,152 | 1,743 |

The [next prediction](PRESSURE_PLAN.md) gave the exact exceptions before opening the two lower doses. All returns took $d$ groups. At seven, nine queries lost one issue. At six, 36 lost one and nine lost two. For 33 to 10 the third mark left at credit 6, reached 10 at credit 16 and returned at 33's credit 15 under either dose. Five groups passed in each case. The issues fell from 15 to 14. [The two hands](CLOCK.md) cannot both be exact simultaneous phases advancing freely at constant rates, even with arbitrary missed turns.

## 2b · What the readers can agree on

On fresh openings 63454 and 63455 repeat the combined calibration and use $p=6$. The [eight-reader table](GEOMETRY.md) excludes exact shortest returns in a smooth static space. Rounding up permits a plane. On the [ten-reader comparison](RING.md) even upward or nearest rounding fails for direct Euclidean returns with separate fixed scales and endpoint waits. The smallest symmetric error allowing a flat fit over all dimensions is about 0.541 groups. Travel restricted to a circle reproduces the ten-reader group gaps exactly. These alternatives refer to the specified tables only.

The native instrument registers one pair at a time on exact replicas. The readers compared 1,260 round trips directly. Each comparison uses their own credits at the cut and two delivered columns. Separately [the network calculation](radar.py) matches payments and follows the latest marks through the full books. It agrees with all 52,748 registered foreign credit entries. Other ordered pairs are calculations from all books. Replicas preserve the working addresses, priorities and every payment byte. These comparisons do not constitute independent random samples or a simultaneous register of all pairs.

## Replay and custody

For the portable checks run `python3 -IBS verify.py` here. [The verifier](verify.py) pins SHA-256 for the canonical uncompressed JSON of the [calibration](calibration.json.xz), [forecast](forecast.json.xz), [three pulses](signals.json.xz), [two doses](pressure.json.xz), [eight readers](pairs.json.xz) and [ten readers](ring.json.xz). The archives retain the settings, station names, fingerprints, payment words and registered columns. [Tests](../../../../test_scalar_survey.py) include a wrong turn, an altered report and a shifted credit.

For native replay use the [law environment](../../../../README.md) with its C compiler. Run these commands here. Each acquisition repeats both work orders and checks the existing archive byte for byte.

```sh
python3 -IB calibrate.py
python3 -IB collect.py
python3 -IB pressure.py
python3 -IB pairs.py
python3 -IB pairs.py --ring
```
