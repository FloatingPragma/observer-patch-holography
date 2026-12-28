# The same source and probe give both signs at one receiver

On held opening 6200, observer 18 counted payments from 17. Adding one source unit at station 22 sometimes **suppressed** one receipt due to the probe at 26 and sometimes **added** one. Neither station moved. The four measured modulo-three inventories were identical across the two comparisons. Both signs also occurred at the other enrolled receiver, 11. This gives a way to detect a source–probe interaction and an explicit control for assigning electric charge from its sign. [Protocol](PLAN.md) · [Bilateral books](books.json.gz) · [Decoded comparisons](readings.json) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=fixed-sites)

## 2a · What 18 can read

Use a complete Level 0 sphere settled by ordinary stock-four service. Give station 22 a source dose and, in a matched copy, give station 26 one additional probe grant. Let ordinary service run to collection. Count arrivals from 17, using the incoming slot and 18's own credit interval. Define the **probe contribution** as this addressed count with the probe present minus the count with the probe absent. The **interaction** is the change in that contribution when 22 gets one further unit. This comparison permits a negative interaction even though every recorded receipt is positive.

| Base source dose | Receipts without / with probe | Receipts after one more source grant, without / with probe | Probe contribution before → after | Interaction |
|---:|---:|---:|---:|---:|
| 2 | 1 / 2 | 2 / 2 | 1 → 0 | −1 |
| 5 | 2 / 2 | 2 / 3 | 0 → 1 | +1 |

Each copy starts at 18's credit 89. In the order shown, its four books close at credits 92, 95, 96, 96 for the first comparison and 96, 96, 96, 97 for the second. The payer confirms every addressed receipt. Pooling the changes in the working stations’ final paid doors gives the signed ternary readings **+1, 0, 0, −1** from the four copies in each row, in the parent's fixed orientation. Three additional source grants preserve that inventory and change how the probe contributes. The absolute loading and the paid histories can differ. [Inventory calibration](../README.md)

We used the two historical openings and eight held opening seeds, each with two receiving priorities. At **both** preselected contacts, every opening and priority admitted a matched pair with identical four ternary readings and opposite interactions. The 448 native clearances include the matched blank/source/probe controls, nine dose settings about (1,1) on each opening, and the registrations in the plan. Priorities can change receipt order; the two priorities of one seed are paired controls.

## 1 · What follows for the whole source cycle

Starting on a settled opening with one resident at each working station, a single extra unit follows the next door of each payer until collection. Compare successive source doses by retaining the resulting door positions. Let M(n) count the probe's additional receipts after n source units have cleared. The theorem on terminal counts permits this serial calculation even for the native exposures funded together. We verified its forecast against every directed count of every archived exposure. It predicts total counts; the credit windows above come from the native books. [Order independence](../../../../../../../../../paper/executable_observer_construction.tex#L495) · [Forecast](cycle.py) · [Bilateral checks](check.py)

On all ten openings the first simultaneous return of the ready doors takes **2,160 source additions**. There is also an opening-independent lower bound. If every hand returns, a station u issues the same integer number k(u) through each of its three doors. Between all-one clearances, conservation gives 3k(u) minus the sum of its working neighbours’ k values equal to the source dose at 22 and zero elsewhere. The collector has coefficient zero. This linear system has at most one real solution: a maximum or minimum of a solution of the homogeneous system propagates along a path to the grounded collector. For a dose of 2,160, the native full-turn books give k(2) = 677. At any return after n source grants the same system therefore gives k(2) = 677n/2160. Since 677 and 2,160 are coprime, *any* positive return between all-one clearances on this roster requires a multiple of 2,160. The ten measured orbits attain that bound. [Earlier reciprocal calibration](../README.md) · [Measured full returns and integer balance](check.py)

A return of all hands restores the probe's marginal count on every door. The sum of M(n+1) − M(n) over the full cycle is therefore zero at each contact, and for any fixed linear combination of their counts. All 108 working directed contacts have a nonzero change somewhere on each enrolled cycle, so each takes **both signs**. This is an exact count over source loadings, with no probability law assumed for which loading an observer inhabits.

## What the electric interpretation would have to predict

Pooling several successive probe paths also recovers a hidden dose on a known opening. On a continuing bank with the opening itself hidden, two trains of probes bracketing the source interval recover a signed, additive inventory. They give an exact obstruction to two equal readings from a single measured unit when no residual remains. [Known-opening experiment](paths/README.md) · [Blind signed measurement and electric premise](blind_meter/SIGNED.md)

In the nine-setting comparison we also added or withheld a grant relative to a fixed one-grant reference at each of 22 and 26. A pure signed product at one contact would have the same nonzero magnitude for all four mixed differences, with opposite signs when exactly one setting reverses. None of the 108 directed working contacts obeyed that pattern on any enrolled opening. The exclusion concerns single-contact receipt counts at these loadings and the tested fixed geometry. Positive and negative **changes of a grant setting** are available in this test. A physical calibration identifying opposite electric charges, work on a free probe, their relative sign and a force at measured separation remains open. [OW-01 and OW-20 scorecard](../../../../../../SCORECARD.md#openwave-standing)

Run `python3 -IBS check.py` for record-only verification and `python3 -IB acquire.py` with the native service dependencies to reproduce the 448 clearances.
