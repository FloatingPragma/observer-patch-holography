# Which particle paid the extra count?

A [change in the order of payments](phase_transport/README.md)
can move across several observers with zero change in total
stock. Two first doors and one transfer of funding prepare it.
The [ordinary stock-four test](phase_transport/STOCK.md)
asks when the change gets past the initial three stations.

Station 8 releases a unit. The observers can follow that unit all the way to collector 37. Against the same preparation with no grant at 8, **collector 36 gains one count**. Every complete assignment of incoming to outgoing funds agrees that somebody else paid 36. One instrument follows who could pay each ticket. The other follows which tickets appear when 8 adds its unit. [Replay the experiment · OW-04, OW-30](https://ldc.floatingpragma.ai/?view=openwave&experiment=collective-current)

On complete Levels 1 and 2, the [last two units](two_remaining/README.md)
met in 43 of 128 ordinary settlements. In nine they met again after
the split. One pair returned to 67 after three more local receipts.
The [early clock comparison](two_remaining/CLOCK.md) tests when two
intervals with the same receipt count have different durations.

In the [first short intake](two_remaining/SHORT.md) comparison,
one extra unit at 0 changes which neighbour can pay. In 16 of 32
fresh cases the first neighbour to receive the extra payment
and the first to pay more are different. [Two outside groups](two_remaining/INPUT.md)
recover the admitted count separately from a single settlement,
including when the first response cannot resolve the size.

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

## What can a neighbour measure after the flight is over?

Give station 7 one plain unit *after* collection. In the three-unit reference it pays station 8. After the fourth unit from 8 has come and gone it pays station 20. Station 20 confirms the new intake at entry 196, credit 97, in both preparations. The identifiable unit from 8 never paid at 7. At station 37 the opposite control is available. The original unit paid there twice, but its post-collection probe still goes to 26 in both exposures. These are actual neighbouring tickets read on fresh forks. The detector uses no switched bits.

Release each probe separately at each of the 38 working stations, on both the reference and joint bank. Each extra payment at a station advances its next outgoing door by one position in the three-door cycle. Thus the number of additional issues modulo three predicts the direction of a fresh probe relative to that station’s calibrated reference direction. Counting just the issues financed there by the grant at 8 gives a rival forecast. Across the two exposures the excess-current forecast matches **76/76** next directions, and the funding-route forecast matches **45/76**. The detector selects the former on all 31 comparisons where they differ. There are 146 matched adjacent receipts and six first debits to collection across the 152 physical probes. [Native acquisition](probe.py) · [Complete directional readings](probes.json)

**Hide the donor and the flight books.** Supply only the commissioned neighbour map, the known cyclic door order and the next directions measured on the reference bank. For each of 38 possible donors and a blank, compute which post-collection directions its released unit would leave. The finite single-unit theorem below justifies using the serial route. In both exposures, seeing station 7 pay through side 1 singles out station 8. The predicted ordered routes have 21 and 11 payments respectively and agree with the previously withheld joint chronology. This identifies the source among the specified alternatives, using its lasting effect on one neighbour. A single admitted unit, known background, calibrated directions and accessible post-collection probe are part of this test. [Direction-only decoder](source.py) · [All possible source comparisons](sources.json)

A second acquisition tests that identification against all the alternatives. For each background we actually released each possible fourth grant (or none), let it clear, and sent the one-unit probe from 7. All **78** predicted directions match a neighbouring receipt. Side 1 occurs only for donor 8 on either background. The blank gives side 0. Other donors share sides 0 and 2, so the instrument cannot identify every donor. [All native source controls](source-controls.json) · [Reacquire](source_controls.py)

## Why one additional unit has a causal track

Corollary 5.3 of the executable-observer paper gives the causal-cut proof for the reference law. [Paper, pp. 11–12](../../../../../paper/executable_observer_construction.pdf#page=11) · [Theorem and proof](../../../../../paper/executable_observer_construction.tex#L710)

Begin at a common committed opening with the same door hands, neighbours and boundary. The reference and joint trials clear completely to one permanent resident at each working site. Fix the eventual background funding by site, and add one spendable unit to the joint trial. The order in each local book (including a delayed grant’s admission) and each ticket's issue before intake constrain the causal cuts. A cut is any prefix containing the causes of every included event.

1. At a station let B be the total baseline spendable funds admitted or initially held, and R its total baseline working receipts. Its final issue quota is Q = B + R. Its first Q debits use the same cyclic sequence of doors in either trial. The joint clearing includes every baseline quota, by the finite stack-count proof given with the bounded flight. The identities of those tickets can be matched across trials even when their receipt order, payloads and funding sources change. [Count monotonicity and delayed grants](FLIGHT.md#why-the-cut-argument-extends-to-delayed-grants)
2. On a joint cut let F be the number of local issues, M the receipts of reference tickets, and X the receipts above reference. Then M ≤ R. If D additional units have already been admitted here, solvency gives F ≤ B + D + M + X. The number of additional issues, max(0, F − Q), is therefore ≤ D + X. Immediately before another above-quota issue, F ≥ Q and F + 1 ≤ B + D + M + X. The additional ledger has at least one unit available there. [Local arithmetic in Lean](CausalCurrent.lean)
3. Credit the source on admission. Each marked debit moves one from a site balance to its ticket in flight. A matched intake moves it to the receiving station. A terminal issue moves it to collection. These balances sum to one from admission onward and all are nonnegative on every cut. The next marked payer must hold that unit. Its next marked door is fixed by its reference hand and prior marked debits. Induction gives the serial one-unit route, in order, on actual joint tickets. The reader checks each matched leg and each intervening local wait directly.

This establishes persistence and propagation of one localized unit of **excess paid current**, relative to a measured reference, through collection. Once calibrated, a station can recognize its contributions by its own door ordinals. The excess can wait at a station with zero spendable stock and take a locally chosen signal from there. An independent charge, phase or energy detector can now be asked which route it follows.

Observers can forecast the issuer’s own credit and journal entry on every payment along this path. First arrivals can occur at different credits. Station 7 reported the difference to 8, and a calibrated load measured its available work during the same flight. [Clock theorem and held forecasts](flight_clocks/README.md) · [Native load probe](flight_clocks/load/README.md)

## Bounded Level 202

The original unit is already at 49 when station 72 receives its extra grant. The reference has 2,202 payments, the joint flight has 3,756, and **1,554** actual tickets form the additional chain. The original pays the new terminal ticket at 2683 (credit 449). The added grant at 72 pays the original terminal ticket at 6316. Four additional comparisons vary the late funding and include both unique and ambiguous origins. [Five comparisons and delayed-grant controls](FLIGHT.md) · [Checked records](flight.json) · [Original acquisitions](../flight_detection/README.md)

On this same bounded patch, a complete turn can hide the passage from a direction-only meter. Station 99 issues three additional payments, all paid by the original. Its later probe goes to 68 through side 1 in both exposures. Its ordinal changes from 644 to 645 and its local credit from 1926 to 1929. At 68 a single extra issue changes the probed recipient from 99 to 97. Reading ordinals and local clocks distinguishes a full turn from zero where the first direction alone cannot. [Station clocks and four matched probe receipts](PATCH_PROBE.md) · [Native controls](patch_probe.py)

## Reproduce

Run these commands in this directory. The first starts from the native cold preparations. The switched trials reacquire the payload interventions. The bounded-patch reader uses archived native flights.

```sh
python3 -B record.py
python3 -B read.py
python3 -B switches.py
python3 -B probe.py
python3 -B source.py
python3 -B source_controls.py
python3 -B chart.py
python3 -B flight.py
python3 -B patch_probe.py
python3 -B cards.py
```

From the repository's `Lean/` directory run `lean ../model/candidate_laws/level_indexed_repair/experiments/collective_current/CausalCurrent.lean`. Lean checks the three arithmetic implications. The identification with the native ticket stack and the conservation argument are given above.
