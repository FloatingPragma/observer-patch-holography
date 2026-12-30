# How much do two remote clocks change when a source keeps absorbing work?

On complete Level 2, home 268 released 384 individual grants. The original catcher, 276, intercepted **158** of them when kept vacant across the flights. Two outer clocks, 78 and 594, counted **80 and 99 fewer receipts** than on the retained, freely paying preparation. Moving the collecting apparatus to home 266 changed the count to 215 captures and the deficits to 195 and 246. Releasing the escrow at the original storage home subsequently delivered every missing count to the corresponding observer and port. [Forecast and controls](PLAN.md) · [384-grant notebooks](held.json.gz)

| Level 2 emitter | Home kept vacant | Captures / 384 | Receipt deficit at 78 | Receipt deficit at 594 |
|---:|---:|---:|---:|---:|
| 268 | 276 | 158 | 80 | 99 |
| 26 | 276 | 102 | 52 | 70 |
| 268 | 266 | 215 | 195 | 246 |
| 26 | 266 | 115 | 105 | 138 |

Without opening either final survey, the finite bounds from the paid doors alone predict 34–120 missing receipts at 78 and 48–155 at 594 on the 268→276 comparison. The observed 80 and 99 lie inside. The final direction readings then remove the bounded turn error exactly.

**What is supplied.** The first unit at the storage home q is moved into laboratory escrow. Each time a free grant pays into this vacancy, q records its receipt. The laboratory holds that unit aside before the next emission. The other arm retains its original unit and pays under ordinary repair. At the end, the laboratory returns all captured work plus the original unit to q. Escrow and the emitter are supplied apparatus. All issues, receptions and changes of receiving door during the flights and final release use the ordinary law.

**What follows.** Use the [independently calibrated clock weights](../README.md). In notation U_y(p), y names the observing clock and p the emitter. Since the vacant home makes zero issues during the train, its measured direction changes over the network give

    captures W = [n U_q(p) + R_q] / U_q(q).

For each outside home y the measured deficit is W U_y(q) plus the direction remainder between the two final surveys. For y=q use W[U_q(q)−1] in place of W U_y(q). The remainder has a fixed bound independent of n. Thus the capture fraction tends to U_q(p)/U_q(q), and the deficit per captured unit at y tends to U_y(q) for y distinct from q. The profile and amplitude come from the paid doors. No clock deficit was fitted. The formulas predict all capture counts and all seven clock deficits exactly once the endpoint directions are supplied. The two donors’ count differences and the final direction surveys also recovered the capture count and storage address uniquely on all 16 preparations, without reading q's capture tally. [Exact checks](read.py) · [Lean identity](../Research.lean)

The remote clock response tracks the amount withheld and its location. Changing the emitter changes the capture fraction. The refund control is stronger than comparing total budgets: the deficits on all six local issue and receipt channels at every enrolled station equal the subsequent counts from reopening the escrow. Integrated counts after refund agree even though the clocks experienced different histories. The observations calibrate a source of **withheld work** and a response of payment-counting clocks. Gravitational time dilation would require an implication for independently calibrated clocks around a weighed source under free propagation.

Run `python3 -IBS read.py`. In the simulator environment, `python3 -IB acquire.py` and `python3 -IB acquire.py --held` reproduce both native acquisitions.

A [held comparison with two source locations and two remote clocks](PROFILE.md) tests the spatial form of this response, allowing independent source strengths and receiver gains. On Level 2 the four measured deficits exclude any positive inverse power of the measured ranges.

In the [equal-capture test](four_station/README.md), each source closes its exposure on its own 512th receipt. Four surveyed work ranges then forecast the sign of a difference between distant clocks. Five clock readings also test the inverse-distance interpretation with independent source strengths and arbitrary additive zero points.
