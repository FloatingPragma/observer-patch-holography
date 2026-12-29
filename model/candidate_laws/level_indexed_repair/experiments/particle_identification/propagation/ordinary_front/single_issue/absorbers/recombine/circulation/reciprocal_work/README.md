# Does reversing the current reverse the reading after it stops?

Observer 1631 launches a single surplus unit around a six-station circuit on the ordinary bounded Level 202 chart. At its first return, reversing its route reverses the work reading of every face around the circuit. After the unit runs freely into the same waiting catcher, only one orientation retains its response. Observer 1628 receives the same ticket in both cases.

| Preparation | What 1631 records | Work change on the central face | Work change on each of its six neighbours |
| --- | --- | ---: | ---: |
| Positive circuit, first return | One credit after six payments | −18 | +3 |
| Negative circuit, first return | One credit after six payments | +18 | −3 |
| Positive circuit after free escape | One return, then payment to 1628 | −18 | +3 |
| Negative circuit after free escape | Two returns, then payment to 1628 | 0 | 0 |

The final two rows subtract the measured effect of a direct 1631→1628 payment. Every row also subtracts its own opening measurement. The two preparations select opposite first doors around the same face. Contact counts order the events. The dates in 1631's book count its own receipts.

## How the observers measure work

Use the [seven faces of the earlier flight](../README.md). Here the new one-grant source is on a face. The earlier source at 158 delivered a unit to it. For each pickup face, its six sellers obtain actual prices on matched copies of the opening or return. Each seller spends six consecutive units of work, going through its three doors twice. When it cannot pay, the laboratory adds one grant and retries. The price of a specified job is the cumulative number of grants at its second occurrence. Subtract the price towards the next neighbour around the face from the price towards the previous one. Sum these six differences to get the face reading. The two parity groups take their measurements on independent copies, so every seller waits for its own grants and receives nothing from another seller during the test.

Exchanging which face carries the surplus and which measures the work gives the same signed change on all 49 ordered pairs. A disjoint pair reads zero. An equal-length outward-and-return excursion also reads zero. A held ten-payment circuit visits the outer boundary of the central face and its first neighbour. The measured face changes are **−15, −15, +6, +3, +3, +3, +6**, the sum of the two individual responses. The common internal edge carries no payment in that trial.

The finite implication follows from the price of a job. With opening holding \(s\leq2\) and next-door rank \(r\in\{0,1,2\}\), its second occurrence takes \(4+r\) payments and costs \(5+r-s\) grants because the seller keeps one resident. A payment raises the rank of its used door by two and lowers each other rank by one. Thus, for an oriented face \(F\) and any observed flight on this domain,

\[
\Delta W_F=-3\sum_{u\to v\ \mathrm{around}\ F}
          \big(N_{u\to v}-N_{v\to u}\big).
\]

This predicts both the exchanged-face measurements and the ten-payment trial without fitting gains. The sign-adjusted seven-face response divided by three is the Gram matrix of their oriented boundaries. Exact elimination on the paid measurements confirms it is positive definite. The coupling of adjacent pickups comes entirely from jobs on their shared edge.

## What survives after release

Leave one vacancy at 1628 and give the surplus to 1631. After its first positive lap the unit takes the free exit one payment later. After a negative lap the next doors send it on a positive lap. The next return ends in the same catcher. These 7- and 13-payment flights run to clearance without further funding or a forced turn. At 1628's first credit its whole local journal, both carried clock marks and all ten original-page fields agree with direct escape. A payment arriving from 1619 instead changes its recorded payer. The programs therefore distinguish a retained loop signal from an orientation that the free evolution erases, even though the catcher alone cannot tell which occurred.

**OW-05, observer measurements (2a) and retention under free repair (1).** These price measurements establish a symmetric positive response on seven purchased, local modes. The [finite magnetic pickup theorem](../../../../../../../../../openwave/MagneticProbe.lean) also requires an independently identified moment on a stationary charge and the same reversible magnetic work in source and pickup. The face measurement responds only to currents on its own edges. Its response at first return has an opposite sign on reversal, while its final response fails this test. This supplies a control on identifying the retained pattern with a resting magnetic moment. Spatial dipole falloff, a Pauli moment and Larmor precession on that same charge remain open. [OW-05 observer comparison](../../../../../../../../../openwave/MAGNETIC_MOMENT.md)

Run `python3 read.py` for the independent archive check and `python3 acquire.py` to reproduce every job and flight with the ordinary engine.
