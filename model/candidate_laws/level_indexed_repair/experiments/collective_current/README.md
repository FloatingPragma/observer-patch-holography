# Which particle paid the extra count?

Station 8 releases a unit. The observers can follow that unit all the way to collector 37. Against the same preparation with no grant at 8, **collector 36 gains one count**. Every complete assignment of incoming to outgoing funds agrees that somebody else paid 36. One instrument follows who could pay each ticket. The other follows which tickets appear when 8 adds its unit. [Replay the experiment · OW-04, OW-30](https://ldc.floatingpragma.ai/?view=openwave&experiment=collective-current)

## Two detectors on the same history

We fully settle two complete stock-four Level 0 spheres, reproduce their preparatory grants and sixteen probe returns, then start the comparisons. The three-unit reference, simultaneous four-unit exposure and separate serial-release control each run ordinary repair to collection. A ticket is identified by its issuing station, door and absolute issue number through that door. The two ends of each internal ticket agree on its payload within that run. Each collector reading below is the last working station's debit through its collecting door. [Acquisition](record.py) · [Working books](books.json.gz) · [Earlier openings and clocks](../four_body_field/README.md)

On each opening we started with one grant each at 0, 1 and 8 and repeated with one more at each of the 38 working stations. Exactly one collector gained one count in all 76 comparisons. In **3** the added unit had to pay that ticket, in **52** it could pay it or another unit could, and in **21** it could never pay it. The assignment test lets any unit present at a station finance its next payment. The identity labels exist only in that calculation. [All 76 comparisons and allowed origins](readings.json) · [Reader](read.py)

Two further preparations have independently archived joint books and previously fitted charts. On opening 1901 compare three grants at 0 and 1 with the same grants plus one at 8. The books force the entire funding route of 8's unit. To get the second route, mark each joint issue that exceeds the closed reference count on its door. Follow its matching intake and the next marked issue in that station’s book.

| Reference grants at (0, 1) | Route funded by 8 | Route of the extra count | Future timelike legs in the existing chart, funding / extra |
|---|---|---|---:|
| (2, 1) | 10 payments to 37, entry 135, credit 66 | 21 payments to 36, entry 137, credit 67 | 18 / 40 |
| (1, 2) | 18 payments to 37, entry 135, credit 66 | 11 payments to 32, entry 137, credit 67 | 34 / 20 |

Credits belong to the respective stations. The timed legs include working transfers and local waits. Both routes fit the same chart in each exposure. The first chart uses two spatial coordinates and fits in three with the last coordinate zero. The second uses three. Proper rates and positions come from the earlier fits. [Coordinate check](chart.py) · [Checked intervals](chart.json)

**Send a signal after the original leaves.** Station 8 can set an early bit before it pays and a late bit just after its first payment, at entry 240, credit 118. At the late switch it holds only its permanent resident. In all 16 switch arms the early choice travels on every payment financed by 8. The late choice travels on every payment in the chain leading to the extra count. Collector 37 reads the early choice and never sees the late mark on that terminal ticket. Collector 36 or 32 reads the late choice. The two detectors recover all four independent inputs with either assignment of the two reserved bits. The switches use a supplied local writer. Controls preserve all contacts and the other three payload bits. An early bit can reach several outlets, so its presence alone leaves the payer ambiguous. [Switched books](switches.json.gz) · [Native interventions and decoding](switches.py)

**Equal-dose control.** Compare the two four-unit histories directly. Moving one background grant from 0 to 1 adds ticket (32, 1, 24) and removes (36, 1, 24). The total stays four. Reading only 32 would misidentify a redistribution as a gain. [All-outlet control](readings.json)

## Why one additional unit has a causal track

Begin at a common committed opening with the same door hands, neighbours and boundary. The reference and joint trials clear completely to one permanent resident at each working site. Fix the eventual background funding by site, and add one spendable unit to the joint trial. The order in each local book (including a delayed grant’s admission) and each ticket's issue before intake constrain the causal cuts. A cut is any prefix containing the causes of every included event.

1. At a station let B be the total baseline spendable funds admitted or initially held, and R its total baseline working receipts. Its final issue quota is Q = B + R. Its first Q debits use the same cyclic sequence of doors in either trial. The joint clearing includes every baseline quota, by the finite stack-count proof given with the bounded flight. The identities of those tickets can be matched across trials even when their receipt order, payloads and funding sources change. [Count monotonicity and delayed grants](FLIGHT.md#why-the-cut-argument-extends-to-delayed-grants)
2. On a joint cut let F be the number of local issues, M the receipts of reference tickets, and X the receipts above reference. Then M ≤ R. If D additional units have already been admitted here, solvency gives F ≤ B + D + M + X. The number of additional issues, max(0, F − Q), is therefore ≤ D + X. Immediately before another above-quota issue, F ≥ Q and F + 1 ≤ B + D + M + X. The additional ledger has at least one unit available there. [Local arithmetic in Lean](CausalCurrent.lean)
3. Credit the source on admission. Each marked debit moves one from a site balance to its ticket in flight. A matched intake moves it to the receiving station. A terminal issue moves it to collection. These balances sum to one from admission onward and all are nonnegative on every cut. The next marked payer must hold that unit. Its next marked door is fixed by its reference hand and prior marked debits. Induction gives the serial one-unit route, in order, on actual joint tickets. The reader checks each matched leg and each intervening local wait directly.

This establishes persistence and propagation of one localized unit of **excess paid current**, relative to a measured reference, through collection. Once calibrated, a station can recognize its contributions by its own door ordinals. The excess can wait at a station with zero spendable stock and take a locally chosen signal from there. An independent charge, phase or energy detector can now be asked which route it follows.

## Bounded Level 202

The original unit is already at 49 when station 72 receives its extra grant. The reference has 2,202 payments, the joint flight has 3,756, and **1,554** actual tickets form the additional chain. The original pays the new terminal ticket at 2683 (credit 449). The added grant at 72 pays the original terminal ticket at 6316. Four additional comparisons vary the late funding and include both unique and ambiguous origins. [Five comparisons and delayed-grant controls](FLIGHT.md) · [Checked records](flight.json) · [Original acquisitions](../flight_detection/README.md)

## Reproduce

Run these commands in this directory. The first starts from the native cold preparations. The switched trials reacquire the payload interventions. The bounded-patch reader uses archived native flights.

```sh
python3 -B record.py
python3 -B read.py
python3 -B switches.py
python3 -B chart.py
python3 -B flight.py
python3 -B cards.py
```

From the repository's `Lean/` directory run `lean ../model/candidate_laws/level_indexed_repair/experiments/collective_current/CausalCurrent.lean`. Lean checks the three arithmetic implications. The identification with the native ticket stack and the conservation argument are given above.
