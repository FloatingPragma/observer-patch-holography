# One local clock dates a returning unit and reads two stores

The [closing report and independent clock test](witness/README.md) extend this calibration to two more route lengths and recover delays even when both receivers miss marks.

Observer 1950 issues a unit and listens for it through a different door. A separately paid neighbour, 1945, supplies the timing marks. After a local calibration on a two-transfer trip, **one period per pair of transfers predicts every completed trip**. On an independently restored copy a work survey gives the same return date to the nearest mark if the survey boundary stays fixed. [Plan](PLAN.md) · [Aperture control](APERTURE.md)

| Guide and selected store | Paid transfers to first return | Periods at 1950 | Predicted from the wide work survey | Same conversion on a narrower survey |
|---|---:|---:|---:|---:|
| Long, 1603 | 46 | 23 | 23 by calibration | 21.38 |
| Long, 189 | 48 | 24 | 24.00 | 22.31 |
| Short, 1603 | 38 | 19 | 19.01 | 17.66 |
| Short, 189 | 40 | 20 | 20.01 | 18.59 |

Both stores start occupied in the table. The same readings hold with the unused store empty. On separate copies, a purchase at the selected store needs one grant for its first issue. If that job needs two, the incoming unit stays there and 1950 receives no answer during the exposure. This identifies the ability to pass on one grant. A particle identification would require additional independent measurements such as charge and recoil.

### Whose time passes?

1950 counts payments from 1945 before the issue and before the returning receipt from 1949. The difference is the elapsed pilot count. On this preparation the **whole local receipt counter advances by one more**, because the science return itself is another credit. With the pilots off, that return is the only new credit at 1950, for both 19 and 24 period trips. The observer can distinguish the clock and science entries by their payers. Identifying a physical duration per modular increment requires a further calibration of this choice of observable.

Observers 1947 and 417 read pilots 1930 and 422. Delaying the issue from pilot 2 to 5 predicts the three-mark shift of their receipts, repeated from 5 to 8. Their raw calendar origins depend on the two preparatory discharges used to choose 189. Subtracting 1947's count at reception from 417's count at reception gives 11 on the long route and 7 on the short one, in either setting. These are differences between the specified calendar readings. Only the return interval uses a single clock.

The apparatus collects every pilot payment immediately, holds the launch for its local mark and parks the first return. Between issue and return ordinary service carries the single surplus. Removing the pilot transactions from **48** timed records recovers every science word of the corresponding 16 unclocked flights up to return or capture. Suppressing the launch leaves only the pilots. A single preparatory issue at 1947 with collection makes the unit turn straight back to 1950. All 16 local standards give one period. On a single uninterrupted flight each arrival at a filled station enables the next payment on the opposite lane. The funded pilot pays once per full sweep. Thus every additional pair of prompt transfers costs one counted period with this phase and ordering. The observer reads only its own journal. A delayed service or a missed pilot would require a separate correction.

### What does the same length unit buy?

On prelaunch copies, each station along the path independently spends a dose N. For two stations a and b, the sum of their own issues less the two cross responses, divided by 3N, gives their squared work distance. Sum the positive square roots over the actual route. For the wide survey, allow the union of the guides, the source region and their neighbours to pay. Other neighbours retain their receipts. With N = 384 the reference length is 36.7963971 work units for 23 periods. The seven other durations differ from this conversion by less than 0.011 period. At N = 96 the error stays below 0.021. Both tests use a separate reference at their own dose. Each nonreference residual is strictly nonzero, checked by bounding the individual square roots. The experiment resolves whole pilot marks.

When only the route stations spend, **every one** of the eight predictions using the wide conversion is short by more than a period. A fresh conversion using the narrow reference brings all errors below 0.001 period. This is a comparison of two active purchases on copies of the same opening. The contact-count rule predicts both sets of elapsed dates without a work price. A physical ruler must specify how the independent calibration transfers across boundaries. Neither route supplies a straight separation in three dimensions.

### Information and the source of the turn

With equal weights on the four independently priced preparations each selected return carries one bit about the local store. The two choices on repeated preparations together distinguish all four bid pairs. The long 1603 arm has exactly the same original bid records as the [regional area and entropy experiment](../regional_work/README.md). At fixed mean work volume and occupation, the entropy of those jointly identified outcomes is stationary at equal weights while the measured work area changes. This rules out using that entropy with this area and any positive coefficient in the stationary balance on that variation. A physical equilibrium and proper area are open. All the return differences here involve direct passage through a store or an independently changed guide. The [off-path test](../README.md) and [reversal control](../impulse_cycle/README.md) test those causes separately.

Run `python3 -IBS read.py` for bilateral tickets, clock transfers and interval bounds. In the simulation environment run `python -IB acquire.py`, `python -IB survey.py` and `python -IB aperture.py`. The [clock trials](clocks.json.gz) and [local standards](aperture.json.gz) repeat at both collar widths. The [wide surveys](survey.json.gz) use the same enrolled aperture and checked working contacts on both collars.
