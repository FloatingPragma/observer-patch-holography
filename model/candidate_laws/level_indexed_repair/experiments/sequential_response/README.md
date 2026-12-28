# Can a midpoint measurement change the returning signal?

Observer 2 can send its second arrival’s door sign to a neighbour and recover that sign on the same unit’s next visit. Switching this meter on or off leaves all **441 transfers** across four isolated flights intact. A different instrument spends one extra unit after the midpoint. That changes whether the original can return through the positive door, even after taking every possible assignment of the two units into account.

## Read the middle sign and ignore it at the endpoint

Fully settle the complete Level 0 sphere with seed 1478 and four units per working station. Give one unit to donor 9, 4, 25 or 12 and wait for collection. On each resulting opening release a single fresh unit at observer 2. Every working station retains its ordinary one-unit holding. The one extra unit pays each leg to collection. Both endpoint books identify the payer, payee, ordinal and payload. Observer 2 calls an arrival from its first priority neighbour (1) **+**, and either other arrival **−**. Its clock counts local receipts.

Reserve one of the five native source labels from the cold opening. Right after its second receipt, observer 2 can set that label if the sign was +, set it if the sign was −, or leave it clear. Its next ordinary payment takes the mark to a neighbour. A zero is read on an actual delivered ticket. Each fork retains the ordinary second receipt. “Ignore” means the endpoint scorer discards the extra report. The selectable label writer is supplied apparatus. The receipt gate, outgoing payments, returning payload and measured door are native.

| Preparation donor | First three signs at 2 | Local credits | First recipient of the enabled mark | Transfers to collection |
| --- | --- | --- | --- | ---: |
| 9 | − − + | 99, 100, 101 | 1 at credit 103, mark − | 110 |
| 4 | − − + | 99, 100, 101 | 1 at credit 103, mark − | 128 |
| 25 | − + − | 100, 101, 102 | 7 at credit 94, mark + | 126 |
| 12 | − − + | 99, 100, 101 | 1 at credit 104, mark − | 77 |

The positive and complemented instruments each decode the middle sign correctly on the third ticket in all four preparations. Disabling the marker, complementing it, or enabling it preserves every subsequent paid door, ordinal, clock reading and the four other payload bits. A rule-level induction explains the transfer. At a common service cut, equal holdings, hands, lanes and priorities determine the same next batch. A receiver adds a delivered bit to its labels by union. The annotation cannot change service with the same future funding and scheduling independent of that bit. On these one-unit flights the first marked debit is immediately after the trigger. Every remaining ticket through collection then carries the bit. The reader checks every leg, including the first remote copy. [Native service](../../service.c) · [Recorded books](books.json.gz)

**2a · Consequence for a proposed clock measurement.** Count each of the four donors once. The three repeat fractions are 3/4 on the first interval, 0/4 on the next, and 1/4 across both. The measured difference in endpoint repeat frequency between marker-on and marker-off is zero. A stationary two-state rotation by equal phase increments, read with the same sharp transverse observable, would give a different result. If its one-step repeat probability is `p = (1 + cos φ)/2`, two uninterrupted steps predict `(2p − 1)²`, while a sharp intervening read whose outcome is discarded predicts `p² + (1 − p)²`. At `p = 3/4` those are 1/4 and 5/8. Both adjacent rates and the independent midpoint intervention distinguish that assignment from the recorded instrument. These fractions are exact for the specified equally weighted enrollments. The original setup writes an ordinary door receipt in every arm. Coherent sign preparation, a transverse meter and equal modular increments still need independent evidence. There is no rest-energy calibration in this test.

## Spend a unit at the same observer

After the second receipt, wait for 2’s own following debit. Observer 2 now has no surplus, and the original is at its neighbour. Admit one fresh unit at 2 at this cut. In the equal-budget comparison admit that extra unit only after the original has been collected. The laboratory supplies the deferred funding appointment. Every primary trial eventually collects both units.

With donor 9, the original alone returned **+** from 1 at credit 101. Early funding causes the two units to meet at station 20. Observer 2 then reads − from 7 at credit 101, − from 13 at 102, and + from 1 at 103. Across every assignment compatible with all the paid books, the original’s **first return** can only be the first −, the second −, or collection without a further visit. Thus the later + is positively excluded as its first return. Across all four donors the event “the original’s first post-midpoint return is +” changes from **3/4 deferred to 2/4 funded**. Donor 9 supplies the entire difference. The unlabelled third-receipt endpoint repeat fraction changes from 1/4 to 2/4. These are different questions. [Individual results](readings.json)

**Why the lineage bound is exact.** Match each working debit to the corresponding receipt by the sender’s door and its ordinal. Start the original at the paid neighbour and the reference at 2. At a debit the original can leave if it is locally present. It can stay across that same debit exactly when another surplus was present to pay. At a receipt the original either arrives with that ticket or stays where it was. Following those alternatives until first return or collection is exhaustive. Each allowed path is realizable by assigning the remaining surplus to the other unit. This uses only local book order, matched tickets and the two certified initial holdings. No scheduler timestamp or secret unit identity enters the inference. [Reader](check.py)

**Transfer and missing arrivals.** Keep the sign rule, three switches and four donors fixed. With the solo query at 1 the adjacent/endpoint repeat counts are 0, 3, 1 of four; at 7 they are 4, 3, 3. Each of those eight additional third receipts carries the correct switched midpoint sign. On the independent seed 1477, the three query settings at 2, 1 and 7 give respectively 0, 2 and 0 second receipts and **zero third receipts** among their four isolated flights each. In the funded control following query 1, donors 9 and 12 nevertheless produce a *marked* next receipt from 13 at 2’s credit 101. Both complete books force the reference to make this visit and the original to go to collection. A stored sign can outlive the original.

This supplies a discriminating apparatus control for OW-03 and an identity check for OW-04. A material phase or a calibrated frequency remains open. To test the coherent interpretation construct opposite relative signs at fixed occupations and measure them with an independently enrolled analyzer, while retaining the return and missing-arrival checks.

## Reproduce

Run from this directory. The first command needs only Python’s standard library and the candidate’s [ticket matcher](../../observer_trials/tickets.py). The second rebuilds both complete spheres and all 24 exposures under the native C service using NumPy and a C compiler.

```sh
python3 -IBS check.py
python3 -B acquire.py
```

[Replay the switched midpoint measurement in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=sequential-response)
