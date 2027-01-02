# Which return has already passed the relay?

**2a and 2b · OW-26 and OW-27 · forecast from the earlier signed books.** Give one more unit to either of two neighbours. The same worker should store it and pay for the same job later. Will the same probe return from the same direction?

Use the [265 loads on opening 1477](WORK_LOAD.md) after the one-unit removal, before top-up. Choose the comparisons by searching the cyclic routes from that record. These are designed tests. Check the following forecasts on native service with both intake priorities and both traversals.

* Give the unit to 1469 or 1352, clear, then give one to 1723. In both cases expect 47 transfers with identical counts on each directed contact, ending at 1852. At 1473 the first payer should be 1596 or 1352 respectively. The first subsequent receipt at 1723 should be number five from 1596 or number four from 1592.
* On fresh copies give the extra unit to 1237 or 1126 instead. After clearance send two single units from 2118, clearing each time. Expect one new receipt between dispatches at 2118 in both cases. At 1836 and 1576 the first arrivals should be one or three receipts apart. At 1836 the second arrival should come from 1703 or 1975, at 1576 from 1453 or 1705. Within the second pulse alone 2118 should count one or four receipts before 1836 receives it.
* For each of these four tests the reserve at 1350 should take no part in the probes. Trigger it afterwards with one fresh unit. Expect a payment to 1471. For the two launches also compare no extra unit, direct funding of 1350 and one unit at 1739.

[Signed records](one_payment.json.gz) · [Replay and native acquisition](one_payment.py)

## Results

All forecasts held. On the first test **1723 has the same signed notebook in both trials**. It can tell which return followed the relay when the observers compare their records. The counts from every contact agree even when separated by direction. Only the order distinguishes the two probe routes.

| First grant after the common preparation | 1469 | 1352 |
|---|---:|---:|
| Transfers before the probe | 11 | 12 |
| First receipt at 1473 during the probe | from 1596 | from 1352 |
| First return to 1723 after that visit | fifth, from 1596 | fourth, from 1592 |
| Triggered job at 1350 after the probe | pays 1471 | pays 1471 |

### How to identify the return

Start each copy with the same 186-unit purchase on the bounded Level 202 patch, placement zero. The two preparations differ by a single payment. On the second copy 1352 pays 1469, which then does exactly what it did with a direct grant. Both fill the last tested vacancy at 1350 via 1237. All holdings agree and only 1352 has a different next door. Neither preparation visits 1723 or 1473 after the common purchase. Their receipt clocks then read 12 and 22.

At clearance no worker can issue. Give one unit to 1723. Only its recipient can continue the chain. Match each issue to its receipt by contact, ordinal and label mask. Stop when the unit fills a vacancy. No origin or rate comparison of different clocks is needed. The positions below index the order of transfers along this one chain.

| Receipt | Grant at 1469 | Grant at 1352 |
|---|---|---|
| Six visits to 1723 | 2, 4, 8, **16**, 32, 42 | 2, 4, 8, **24**, 32, 42 |
| First visit to 1473 | 18 | 20 |

The first 13 payments agree through the arrival at 1352. Its next payment goes to 1469 or 1239. This puts the first visit to 1473 on opposite sides of 1723's fourth return. A report of the first payer at 1473 distinguishes the two cases. At 1723 the incoming sequence itself is 1592, 1596, 1856 twice on both copies. The [native service](../../../service.c) only fills empty pages and increases the two carried marks. The acquisition checks that all of these are still zero at 1723 and its three senders through the end of the pulse. Even inspecting discarded entries adds no distinction there.

### Can 1723 read a clock made by pooling its neighbours' receipts?

Between successive receipts at 1723, count all receipts within a specified number of contacts of 1723. Exclude the opening receipt and include the closing one. This is an exact comparison once the books have been matched.

| Maximum contacts | Gaps 3→4 and 4→5 after 1469 | Same gaps after 1352 |
|---|---|---|
| 0 | 1, 1 | 1, 1 |
| 1 | 4, 4 | 4, 4 |
| 2 | 7, 8 | 8, 7 |
| 3 | 8, 11 | 11, 8 |
| 4 | 8, 14 | 14, 8 |
| 5 or more | 8, 16 | 16, 8 |

At distances exactly 2, 3, 4 and 5 the first gap gains 1, 2, 3 and 2 receipts respectively. The second loses the same numbers. Any fixed nonnegative radial weighting positive at one of these distances reverses the ratio of the intervals. No deterministic timing rule using only 1723's complete delivered history can do this, even allowing a different constant unit per copy. For the last row a common ratio would have to fit both 1/2 and 2. With relative error at most e per interval this requires (1+e)/(1−e) ≥ 2, hence e ≥ 1/3. Equal estimated intervals of 32/3 attain the bound. A later collective reconstruction and an instrument with additional information remain possible.

### Two launches and a separate control

On the second test the extra payment is 1126 to 1237. The same 1350 stores one unit and only 1126 changes its next door. The launches from 2118 occur at local receipt counts 102 and 103. For each receiver identify the first visit of each chain on comparison. The gap is the difference of those two local receipt counts.

| Receiver | Grant at 1237, gap and payers | Grant at 1126, gap and payers |
|---|---|---|
| 1836 | 1 · 1975 then 1703 | 3 · 1975 twice |
| 1576 | 1 · 1705 then 1453 | 3 · 1705 twice |
| 1975 | 2 · 2118 twice | 3 · 2118 twice |
| 1977 | 1 · 1838 then 2118 | 1 · 1838 then 2118 |

On the **second launch alone** both paths start 2118 → 1977 → 2118 → 1975. Before the first receipt at 1836, observer 2118 receives zero or three further payments after that reissue. This comparison spans no wait between grants.

With no extra unit the first chain stops at 1350. A direct grant at 1350 makes it continue to 1471 and 1354. The four receiver readings above stay in the first column. A grant at 1739 takes 21 payments to fill 1350 and gives the second column. Thus simply having the unit at 1350 fails to predict the readings. In both main pairs the probes avoid 1350 entirely. On those very copies the later trigger at 1350 still pays 1471, which pays 1354.

**Scope.** The tests use supplied vacancies and individual releases. The observer comparisons establish receipt counts and incoming contacts. A return after a visit is identified retrospectively. It need carry no report from the relay. Establishing gravitational delay and deflection requires an independently identified light signal, calibrated intervals and bearings, and a source comparison that separates gravity from this change in routing. The recoverable job by itself establishes no gravitational mass.

Run **python3 -IBS one_payment.py** here. In the simulator environment **python -IB one_payment.py --native** checks the signed archive against all 28 trials.
