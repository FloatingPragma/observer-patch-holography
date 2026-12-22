# Folio Coincidence with marked priority

[Overview](README.md) · [Implementation](candidate.py) · [Observer measurements](SCORECARD.md)

## Accounts and contacts

Use a registered [OPH federation](../../executable_model/carrier.py). Each home h has three neighbouring homes. At h distinguish twelve cyclic account labels t, called tabs. A holder is one account with address $12h+t$. It keeps a signed integer balance and its own number k of earlier payments. The tabs are supplied labels. They are distinct from the cell's twelve internal ports.

For every holder $(h,t)$ form a group consisting of that holder and $(h',t-1\bmod 12)$ at each neighbouring home $h'$. Join every pair in the group. The resulting contact graph has twelve distinct contacts per holder, six on its own tab and three on each adjacent tab. The implementation checks the degree. This graph, its labels and the priority below are part of the specification.

## One visit

1. Choose a positive holder. Give ordinary tabs priority over marked tabs 2 and 10. Among ordinary positive holders use the lowest address. When only marked holders are positive, take the least prior payment count among them, then the lowest address. A control reverses the address tie rule.
2. Draw four independent integers uniformly from $0,\ldots,143+k$. An answer is yes for a draw below 144. A word is the four-bit mask of yeses in draw order, first answer in the low bit. For each of the first two answers record the draw modulo twelve if yes and $-1$ otherwise. Record a coincidence when both names exist and are equal.
3. On a refusal keep the balance and k. Record the entire word and ask again. Only four yeses together pay. Choose one of the twelve contacts uniformly, debit one unit, credit that contact one unit and increase the sender's k by one. This completes the visit. Reapply priority.

Only a payment changes eligibility. The queue therefore keeps the same holder through refusals. Every attempt uses four fresh draws. The pseudorandom replay uses one Python Random stream per address, seeded by the text `Folio/{seed}/{address}`, and chooses from the sorted contact list. The probability calculation treats the draws as independent. The priority reads the set of active holders across the sphere. A local physical implementation of that choice is open.

## Memory and agreement

A sender increments its local version at every attempt. A recipient increments its version on receipt. The same payment appears on both reports with both addresses, incident versions and balances just before the change. Every home retains opening balances, final versions, attempted words, names, outgoing events and receipts. Only the balance and the prior payment count at a holder enter its subsequent eligibility and local probabilities. The other fields serve comparison and audit. Classical storage grows with the history. No finite quantum memory or reset is assumed.

At settlement every home starts with its own report and repeatedly shares the reports it has with its three neighbours. The implementation checks complete delivery to home 0 and the last home. Both read the same history. These are two witnesses to one trial. Delivery gives retrospective access. Neither a delivery round nor a version increment supplies a global time.

The [reader](readings.py) checks matching copies, balances, version continuity and every refusal block through payment. It uses one ordering consistent with the incident versions to traverse the reports. For the clock comparison the send precedes its receipt. An incoming payment constrains later sends at its recipient. It gives the sender no access to earlier events at the recipient.

## Settlement and dependence on order

A payment conserves the signed sum. With sum zero and no positive balances, all balances vanish. Under independent draws, at every finite k the probability of payment on an attempt is $(144/(144+k))^4>0$, so each funded visit finishes almost surely.

On a finite connected contact graph fix a holder with negative balance while one exists. Before any debt decreases, a payment that moves one positive unit along a shortest path to that holder reduces by one the sum of distances of all positive units to it. Such a choice has probability at least $1/12$ at each payment, whichever positive holder is eligible. A payment into any negative account instead reduces total debt by one, which suffices. The initial total debt times the graph diameter bounds the number of consecutive favourable choices needed. Thus each block of that many payments has a uniformly positive conditional probability of reducing debt if any remains. Iteration gives almost sure settlement for the ideal draws. This gives no fixed deadline.

Fix the sequence of paid destinations at each holder. Suppose a legal execution were about to exceed a settled execution's payment count at some holder for the first time. Its outgoing count there equals the settled count and it has received at most the settled number of credits. It cannot be positive. Thus two completed legal orders have equal payment counts. With the same local streams they consequently use the same local words and destinations. Incident versions can differ. The [two-order check](test_candidate.py) preserves this distinction.

## Preparations

Each row specifies every home's opening on the four listed tabs. The remaining balances and all payment counts start at zero. The arms are distinct histories. The reflection on 12 is fixed by the preparation before any measurement.

|Stream|Tab 0|Tab 2|Tab 4|Tab 10|Orientation|
|---|---:|---:|---:|---:|---|
|20270711|−28|−13|36|5|As listed|
|20270712|−28|−13|36|5|Reflect the row by $t\mapsto -t\bmod 12$ before repair and undo the reflection for comparisons|
|20270713|−28|14|0|14|Symmetric control|
|20270714|−24|−6|24|6|Smaller imbalance|

The [runner](runner.py) takes levels 0, 1 and 2. Other input seeds keep the fourth opening and select another stream. It exports a summary of all twelve local holders after delivery. Only the four listed streams on level 1 have registered comparison bounds. The Python function `candidate.run(seed)` returns the full delivery for a listed stream, with level 1 as its default. [Verification](replay.py) encodes the ordered list of delivered pages as compact JSON with sorted keys and hashes the bytes with SHA-256. No file of simulated inputs or saved destinations enters the repair.
