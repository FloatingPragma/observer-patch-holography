# Can W see a relative phase on the first receipt?

**2a and 2b · W can choose which of two distinctions to read.** One choice gives equal counts on two preparations. Another tells them apart every time. This looks like changing the phase of a qubit while keeping its populations fixed. A third choice shows that the two answers can coexist. Even using just one number from W’s first receipt, a positive quantum model respecting the same source mixture must make the two sharp tests commute.

## One number on one payment

Give each of N (33358336), W (32670721), P (33363969) and Z (33358343) one unit. The exterior is empty. There are no masks, earlier payments or commissioning orders. The owners have their ordinary opening information. W’s own opening is identical in all four cases.

* The first switch sets N’s first door to 0 or 1. Call its value u.
* The second switch exchanges the starting doors of P and Z. Use (1,2) for v=0 and (2,1) for v=1. W starts at 0.

Choose a measurement by ordering two grants to N and three to P. Let the entire collar clear after each grant. These orders are supplied by an operator. No one schedules individual payments. At its first credit W reads the [credit count sent by N](../../../../../../../../../../SPEC.md#observer-notebooks-and-agreement). This is the first entry after W’s opening. No shared zero or duration enters.

| Measurement order | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|
| NPPPN | 2 | 2 | 1 | 1 |
| PPNNP | 2 | 1 | 2 | 1 |
| NPNPP | 2 | 1 | 1 | 1 |
| NNPPP | 1 | 1 | 1 | 0 |

Each column is one choice of uv. For example, fix v=0 and use the two values of u equally often. Then do the same at v=1. On the first order W reads 1 or 2 equally often for **both** preparations. On the second order it always reads 2 for the first preparation and 1 for the second. The equal weights come from the experimenter. The individual answers come from actual payments.

Why test the third order? W sees 2 **only** for 00. The probability of this event is 1/2 with either switch fixed at zero and vanishes with either fixed at one. An effect on a qubit cannot do this. It would have to vanish on two different rays and would therefore vanish everywhere. [The finite proof](PROOF.md) handles arbitrary dimensions, including the assumption about mixtures.

## Can W check both answers in a single run?

Yes. In PPNNP the first mark is 2−v. N's first paid door, delivered with that same payment in the direct frame, is u. Even a reader ignoring that field obtains u from the **second** credit mark, 4−u. W’s own four contact codes are always 5,0,5,1. Removing the marks and direct report erases the distinction.

All ten permutations were checked on both bounded Level 202 collars, with opposite traversal orders. For a fixed source every permutation gives the same counts on every directed contact and the same final holdings and doors. The [independent replay](read.py) checks all books, each delivered mark and the first paid door against the [records](records.json.gz). The search used these four preparations to choose the orders. These are exact finite comparisons, with no sampling or independent statistical validation implied.

## How far does the conclusion reach?

From that same quiet preparation a different instrument can supply 1,17,2,2 additional units at N,W,P,Z before releasing service. The [native check](complete.py) reproduces the [free releases](../free_release/README.md) on both collars. W distinguishes all **243** combinations of four starting doors and one common exterior door by its tenth receipt. This includes every source above. No earlier observer’s book is given to W.

Consequently any two probability distributions over those starts that agree on **all** available W experiments are identical. The ten-receipt test alone gives each start its own outcome. To test a source outside this argument, find two different preparations that remain equivalent under the allowed measurements after pooling, yet have incompatible sharp decompositions. A proposed restriction on W’s instruments needs an independent physical reason. The result does not decide what other sources, histories or observer algebras are available on the law.

## Replay

From this directory run `python3 -IBS read.py`. With the reference dependencies run `python3 -IB acquire.py` for the 80 five-grant trials and `python3 -IB complete.py` for the 486 tests of the alternative instrument. The latter checks the free-release archive, avoiding a duplicate set of books.
