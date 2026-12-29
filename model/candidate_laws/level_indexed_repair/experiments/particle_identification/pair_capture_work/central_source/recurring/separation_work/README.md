# Price the separated pair before bringing it back · OW-16 and OW-31

Two distinct donors pay 389. The experiment moves one grant-equivalent along an ordinary corridor and leaves the other at 389. **With the pair still separated and every working door restored, separation costs 2, 3 or 4 grants at one, two or three contacts. The exterior neighbours can spend exactly those 2, 3 or 4 grants immediately.** Turning the source to its other setting preserves both readings. The intermediate measurement resolves where the supplied work went before anyone asks the pair to return. [Observer records](books.json.gz) · [Independent reader](read.py) · [Replay](replay.json)

### Identify the deposits and measure both ends (2a, 2b)

Start on the two [paid source settings](../README.md) after the same two free probes on the complete Level 2 sphere. Each working home has one resident. In the bypass setting the next door at 389 pays 390. The actual source turn changes that next payee to 412. Donors 138 and 412 now each purchase a full turn and deliver one witnessed payment to 389. Their other four payments are part of the common preparation, and the donor doors return to their openings. We subtract this preparation separately for each comparison. The two deposits were delivered independently. Following their sum permits a work measurement without assigning a persistent identity to either unit of stock.

The route from 389 goes to 390, then 387, then 420. Choose one of these as the far endpoint and allow only the enrolled corridor homes to issue during the assay. When an issue is permitted, its actual next door pays. Exterior neighbours keep their receipts until the work test on a separate copy. The remote separation is a count of surveyed contacts. The laboratory supplies the appointments. This is a purchased transport job.

At each endpoint separately, try to buy all three of its outgoing payments with the other homes held. Admit a grant only when a zero bid fails. With the two grants together, 389’s three jobs cost **one** and the far endpoint’s three jobs cost **three**. At the separated cut they cost **two each**. Every intermediate home still needs three. Rejoining restores the original one/three reading. Both payer and recipient record each witnessed contact.

### Preserve the source setting while the endpoints are apart

Require a paid chain from 389 to the chosen endpoint and restore the starting doors before measuring the separated state. At that cut 389’s next actual payment is again to **390 on bypass or 412 after the turn**. Each other corridor home’s first payee also agrees with its own starting reference. On another copy of this cut, buy three payments at every exterior neighbour of the corridor. These neighbours have no direct edges to each other. They can therefore buy their jobs together without spending one another’s proceeds. Their aggregate reduction in the price is the independently spendable work credited below.

| Far endpoint | Survey contacts | External grants for separation with doors restored | Exterior three-job baskets, before / while apart | Credited work while apart | External grants to rejoin with doors restored |
| --- | ---: | ---: | ---: | ---: | ---: |
| 390 | 1 | 2 | 12 / 10 | 2 | 2 |
| 387 | 2 | 3 | 15 / 12 | 3 | 3 |
| 420 | 3 | 4 | 18 / 14 | 4 | 4 |

Both source settings give every entry. For 387 and 420, rejoining starts with a paid forward delivery from 390 to the far home before the ordered chain returns from there to 389. That support grant is included. The exterior basket prices after rejoining are 8, 9 and 10 respectively, accounting independently for the rejoining grants.

**Why this is the minimum gross bill on the corridor.** On a route of $d$ contacts, each of its $d$ forwarding homes must issue at least once. Restoring its cyclic door forces a full turn. The starting home has two neighbours outside the path and the other forwarding homes have one apiece. This forces at least $d+1$ exterior payments. The receiving endpoint may keep its door throughout. Total stock on the path is the same when joined and separated, so the outside funding must cover those payments. Each recorded arm attained the bound. For the three-contact route this predicts four external grants directly from the surveyed path and prescribed jobs. The same argument applies to the reverse route. All exterior tickets are bilateral working payments.

### Make the source change the early price

A faster first delivery leaves some doors advanced. On bypass the pair reaches the prescribed split without extra grants. On the turned source 389 first pays **412 and 138** before it can pay 390. One grant gets the joint preparation to its first intended delivery. A second leaves the prescribed grant-equivalent at 389. The exterior basket is already two grants cheaper. If only 138 or only 412 provided the original deposit, first delivery after the turn needs two grants and no refill at 389. These controls distinguish initial funding from the final price of the prescribed split.

At this early cut 389 faces 412 on both arms. The bypass has advanced once and the turned source has advanced three times. Where 390 is an interior sender it now faces 389; where 387 is an interior sender it now faces 408. The far endpoint itself has yet to issue. This early comparison cannot keep the two original source settings distinct. On the branch that requires restoration only after the return, the minimum round-trip bills are 4, 5 and 6 grants. All are independently spendable outside the path. Requiring restored doors at *both* measurements gives the larger two-leg bills derived above.

**Scope.** With the source and apparatus restored at the separated cut, the positive cost of moving the deposits is fully recovered in the exterior work meter. This rules out a residual binding deficit for these two grant-equivalents under the stated scalar work comparison. A different response, such as a source-dependent spectral phase or interaction energy that these purchases do not measure, remains open. Zero net work on a reversible round trip alone could also hold for a bound system. The mounted chamber and a freely bound microscopic pair require their own energy calibrations. [Earlier joint-release experiment](../../../README.md) · [Mounted source response](../../../../../outer_binding/source_rank/README.md)

Run `python3 -IBS read.py` to check every bid, local word, endpoint price, route and credit. Run `python3 -B acquire.py` with NumPy and the native build tools to repeat the paired preparations, the two single-donor controls and the measurements. [Acquisition](acquire.py)
