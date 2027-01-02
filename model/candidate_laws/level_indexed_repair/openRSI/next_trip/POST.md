# A report that preserves the next trip

**2a and 2b · Bounded Level 202, opening 1522.** On the [640 preparations](README.md), three fixed observers can report the missing distinction to 226 and 389 **before** release. The report costs two bits. Count incoming payments from the supplied start of reporting. At 226 read through receipt **6**, at 389 through receipt **7**. With the previous depth-eight description, either reading predicts both payer lists and the index at 226 of the first receipt after the visit to 389, including possible absences. In every complete purchase the later trip follows the same signed contacts as without reporting.

This is a conditional prediction. A receiver needs the earlier description or equivalent information and the answer table for this catalogue. Neither the counts nor a service turn give elapsed time.

## Three fixed reporters

Keep the [same first funding and second adjustment](README.md#records-and-prediction). Each reporter remembers the first incoming payer on the second adjustment. At the supplied clearance set the following two reserved bits on that reporter, leaving them unset on absence. Each line is applied independently.

| Observer | Set the low bit if paid first by | Set the high bit if paid first by |
|---|---|---|
| 70 | Never | 97 |
| 191 | 148 or 226 | 226 or 236 |
| 195 | Never | 240 |

Every payment propagates the sender’s marks by the usual inclusive OR rule. Each endpoint takes the OR on its own receipts. No reporter selects a question from the prior class. The laboratory supplies the rule, cut, two unused bits, local marking operation and boundary funding. The law handles transport and settlement.

**Why this is enough.** The [preparation reader](post.py) groups the trials by the five earlier balances and the ordered second adjustment entries inside depth eight. It checks the table in both directions. Within every group, equal OR gives equal predicted answer and equal answer gives equal OR. The counts of codes 0 through 3 are 338, 86, 145 and 71. The 590 prior classes therefore split into exactly [606 classes](README.md), with no unnecessary separation for this question. Reserving the bits from initialization keeps all 590 distinctions.

**What is minimal.** One prior class needs four answers. Hence at least two bits are needed for a single extra symbol given just that prior. Among the 100 pairs within prior classes, 50 require different answers. For each of 6,426 workers list which of these 50 its entire signed second adjustment book separates. There are 25 distinct lists. No union of two covers the 50. Three fixed reporters suffice even using just the selected first payers. These lower bounds concern this report based on the earlier books. They do not cover adaptive questioning or the information carried by new probe traffic.

## What it costs to deliver

At each reporting turn admit one unit per collector door, then clear. There are 222 workers with one such door and 104 with two. The last paid doors form a forest leading to collection, checked in [the replay](bounds.py). Every worker makes exactly three issues, one per door. Every working stock and next door returns to its starting value. The collector gains 430 units. The [order proof and sharp bounds](BOUNDS.md) give a guarantee of receipt 9 at 226 and 10 at 389 even for a wider class of funded service orders.

For the actual reference service [the local books](post.json.gz) give the following shorter bounds. Read a zero only after the indicated number of receipts, even though there are 338 zero reports.

| First receipt count with the complete OR | 0 for a blank | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 226 | 338 | 64 | 1 | 117 | 34 | 0 | 86 | 0 |
| 389 | 338 | 73 | 8 | 12 | 124 | 5 | 7 | 73 |

The thresholds 6 and 7 are sharp for the cumulative OR on this service. At **every** earlier fixed receipt count some equal prior and equal OR predict different answers, even allowing a different decoder at each count. After three turns both readers have nine receipts. Thus 1,290 additional units suffice on this menu. The laboratory still waits for clearance before releasing one unit at 226. No other funding follows. The next doors and working stocks agree, so by induction every signed step of this single surplus agrees up to collection. Journals, lifetime counts, marks and collector totals need not agree.

## Controls on the same bank

The native acquisition ran sixteen turns to cover even a bound of one newly reached edge per turn. The three reporters are 10, 1 and 13 links from 226, and 11, 4 and 16 from 389, respectively. We infer the shorter purchase from the measured prefixes and the restoration at **each** clearance. The runs with three turns followed immediately by release were not separately acquired.

* **Full funding.** On all 640 settings the old and new trip agree entry by entry after stripping payloads. On the 44 ambiguous settings reverse traversal of the service loops gives identical reporting entries. Swapping the two bits reverses just those bits. Silence removes them. With both complete unmarked endpoint books, the prior still leaves 12 conflicting pairs and up to three candidate answers. The full marked books give exactly the same partition as the aggregate given that prior.
* **Withhold one unit at 228 on the last turn.** On all 44 this changes a next door. Twelve pairs of endpoint reporting books differ from full funding. No subsequent trip changes.
* **Withhold one unit at 707 on turn four.** A [second native run](post4.json.gz) compares four full turns with three full turns followed by that omission on the 44 cases. The complete turns match the first acquisition through turn four. The omission changes 30 paths and **six answers**, as predicted from the earlier books. These are first setting 0/0 or 1/0 with second donor 51, 103 or 105. At 226 the trip payer list changes from empty to 181, 277, 191. At 389 it stays empty or stays 450, 328, respectively. There is no matched return. Both endpoints still recover their starting next door. On the deficient turn 226 gets no receipt and 389 gets three. Do not infer clearance from a local silence.

## Why the earlier information matters

Even if 226 and 389 pool their signed payment entries on both adjustments and all sixteen reporting turns, the 640 preparations give just 43 distinct pairs of such records. Only 230 trials belong to groups with a unique trip answer. A best deterministic lookup gets 518 right under equal weights. On first setting 0/0 the second donors 45 and 185 are indistinguishable by this comparison. One predicts just 277 at 226 and no visit at 389. The other predicts 277, 191, 181 twice at 226, three receipts at 389 and a matched return at receipt four. The historical record available to the pair matters even when every delivered mark agrees.

## Replay

Run `python3 -IBS post.py`, `python3 -IBS bounds.py` and `python3 -IBS delivery.py` here. The [reader](delivery.py) checks both receipt archives and the stored digests of the signed trips, including the two deficient purchases by independent sequential settlement. Issue counts and final doors there are fixed by least action. It makes no claim of identical payment order during a deficient turn.

Run `python3 -IB mail.py` and `python3 -IB mail.py --short` with the reference engine and NumPy for [native reproduction](mail.py). The opening uses stock four and reversed priority. Two bits are cleared before warming. The remaining payloads and all original signed preparation contacts are checked on each branch. The acquisition records local payment bytes, the number of altered next doors and a digest of the complete subsequent signed route. The native checks also compare working stocks, collector gains, issue counts and the complete routes directly. These tests address the information and disturbance of this finite comparison. They supply no independent calibration of energy, distance, proper time or gravity.
