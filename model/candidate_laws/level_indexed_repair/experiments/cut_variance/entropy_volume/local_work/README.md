# Which neighbour can observer 66 pay next?

Observer 66 can afford one immediate payment when the eighth signal arrives from 45, and one when the ninth arrives. On one placement the free payment changes destination from 43 to 95. Both neighbours record the payments on their own clocks. This is the same placement on which 45's two signals arrive one receipt apart at 66. [Enrolled tasks](PLAN.md) · [Dated payments](tasks.json.gz)

## What the three neighbours measure

Start from either of the two bounded Level 202 openings, use all eight four-grant placements and run the existing two-site probe with the source reporter off. At each of the two receipts, repeat the next service with 0, 1, 2 or 3 additional grants admitted at 66. Each of the three neighbours identifies the fresh ticket by its sender, door and ordinal, checks its payload and dates its arrival. The task price is the least added funding that obtains that neighbour's payment on this service. Every row below is a complete dose series. There are 128 interventions. Signal ranks, preparation, grant unit and service deadline are specified by the experiment. [Earlier source detector and probe](../material_probe/README.md)

| Preparation | Pulse from 45 | Price to pay 43 | Price to pay 95 | Price to pay 45 |
|---|---:|---:|---:|---:|
| Both openings, all placements | 8 | 0 | 1 | 2 |
| Opening 1500, placement 11 | 9 | 2 | 0 | 1 |
| Other seven placements on 1500 and all eight on held opening 1501 | 9 | 0 | 1 | 2 |

At each gate the four doses elicit 1, 2, 3 and 3 distinct payments respectively. Two additional units pay all three neighbours together. Any single-gate reading invariant under permuting the three task names has the same value on all these preparations.

## Why the free task moves

The service retains one unit, pays at most three neighbours, and advances one position in a cyclic list for each payment. If the next turn has *s* spendable units, the price of its *j*th payment is max(0, *j* − *s*) for *j* = 1, 2, 3. The zero- and one-grant trials establish *s* = 1 at both ends. No laboratory grants reach 66 between the gates in the ordinary run. Its unchanged spendable balance means that each newly received unit is accounted for by an issued payment over the interval.

Observer 66 can check that accounting directly. On placement 11 of opening 1500 its book contains one intervening issue, to 43. Every other book contains three, to 43, 95 and 45 in succession. Three payments bring the hand back to its original position, and one advances it to 95. This proves why the new work reading tracks the clock gap on this domain. Counting the rotation as independent evidence of greater source energy would count that same contrast twice. [Clock and service-order control](../clock_decision/receipt_order/README.md)

Whether the free destination changes is invariant under a common renaming of the doors. It agrees with the independent yes/no test at 45 (payer 26 at credits 1933 and 1935). On opening 1500 the squared change in the three prices is six on placement 11 and zero on the others. For the published pair-preserving exposure with placement-11 probability (1 + *t*)/8, the mean squared change is 3(1 + *t*)/4. On opening 1501 it is zero throughout. The readings identify a directional redistribution of available work. A source of gravity still needs an independent stress or energy calibration and an implication for observers' ranges, clock rates or light directions. [Source probability and entropy](../README.md)

With the same funding paid once at the same pulse, allowing time for a neighbour to return a payment lowers 54 of the 96 task prices. The joint prices at the two long deadlines have the same distribution as the source correlation varies. [Prices through clearance](clearance/README.md)

Run `python3 -I -S -B read.py` here to check every price against its dose series, the two observers' archived books and the ensemble calculation. Run `python3 -I -B measure.py` to regenerate all dated payments in memory and compare them with the archive.
