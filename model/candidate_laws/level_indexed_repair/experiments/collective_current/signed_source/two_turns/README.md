# Can a three-valued source reading predict either of two turns?

**Three different source readings gave the same two turns and paid the same observer.** On a prepared Level 202 apparatus, each of three sources released one unit. Its first thirteen payments followed the enrolled route to 33358363. We let the unit continue through two adjustable junctions. It made 21 payments in all. Reversing either junction changed the turn there. Changing the source or the two remote payers left both turns and the paid work unchanged at fixed junction settings. After the flight, 85 reporters could still distinguish the three source values. [Plan](PLAN.md) · [Payment records](books.json.gz) · [Post-flight probes](inventory.json.gz)

## What the observers measured

The three launch sites were 32670748, 32676866 and 33358336. The receiver 33358363 had one resident to let the arriving excess move on. Each junction was prepared in one of two ways. An operator gave one unit to the junction, which paid its first neighbour, or gave that unit directly to the neighbour. Both preparations left the same spendable stocks. The witnessed payment advanced the junction to its next door. No further switch or funding intervened during the 21 payments.

| Observer comparison | With the grant placed at the neighbour | With the grant paid through that junction |
| --- | --- | --- |
| First junction 33358361, after its first receipt | Pays 33358338 | Pays 33358348 |
| Second junction 33363999, after the two branches meet | Pays 33363992 | Pays 33363994 |
| Work before the two closing receipts | 33363981 records one task and 33363989 records zero | 33363981 records zero and 33363989 records one |

The last line follows the setting of the second junction. The first setting can be chosen independently. Each task requires one extra unit above a parked resident. Granting that unit locally to either task payer calibrates the corresponding witness. Each witness receives a separate closing ticket. A successful witness records the task at credit 1 and the closer at credit 2. A blank witness records the closer at credit 1. The work sign is the difference of these two task counts. The two directions have a physical meaning here as named payees on matched tickets. A transverse distance or a force per unit field would need its own calibration.

For each of the four switch pairs and both receiving priorities, there were four further choices. Each of two remote collectors received one payment, and either of two neighbours could pay it. All three unmarked donor flights reproduced the directly calibrated turn and work at every setting. A second series put one source bit on each flight. Both junctions and the chosen witness received the bit, and the same turn predictions held. There were **96 unmarked flights, 96 marked flights and 128 standards or blanks**. Every issue on a scientific flight had its matching receipt. [Decoded counts](readings.json) · [Native acquisition](acquire.py)

## An independently read source value on the same exposures

After the closing tickets, operators made a terminal test on fresh copies of the apparatus with the 85 reporting sites parked. All setup, flight and closing journals matched the first acquisitions exactly. Each reporter then received one grant and disclosed its first paid direction. The reader uses the three-door chart to recover the relative weights on the previously enrolled 36-site support. There is one free coefficient modulo three. Calling 32676866 positive fixes its orientation. The sum of the 85 measured door offsets gives a reading relative to the blank with the same two junction settings and the two zero-weight bystander payers. On this support the stock at each reporter is one at comparison, so its term cancels between arms. [Probe acquisition](inventory.py) · [Independent receipt and meter reader](read.py)

For example, set the first junction by a payment and the second by a direct grant. Let the first remote collector receive from its positive neighbour and the second from its zero-weight neighbour. Launching at 32670748, 32676866 or 33358336 gives respectively **+1, −1 or 0 modulo three**. In all three exposures 33358361 pays 33358348, and only 33363981 receives task work. Conversely, after subtracting each setup's matching blank, the scientific source contribution is constant as the switches change both turns. Every switch pair admits all three values. The experiment tests 2a, the work and source readings, and 2b, the shared order of the two turns and the paid task on the same flight.

For OW-01 and OW-20, the test excludes a source-dependent response to these two paid switches, on these prepared paths and at one-task resolution. The source reading is a conserved quantity of the specified finite meter. Its value alone supplies no measured electric coupling on this flight. A useful next comparison would change a field calibrated on an independent reference and follow the same incident preparation through two such encounters. [Reference scorecard](../../../../SCORECARD.md#openwave-standing) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=signed-source)

Run `python3 -B acquire.py` and `python3 -B inventory.py` to reacquire the original and reporting apparatus on two collars each. Run `python3 -IBS read.py` to verify the records with the standard library.
