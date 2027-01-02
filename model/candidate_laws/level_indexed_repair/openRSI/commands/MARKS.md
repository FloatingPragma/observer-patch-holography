# One delivered clock reading completes C's prediction

**2a and 2b · Level-indexed repair v0.1.** At C's next specified receipt from B, C can tell what U will read at two later payments if the command ends here and service continues passively. C uses its own signed book, one mark delivered from V and the announced command. Across **912 runs** on four selected openings, the prediction matches **1,776 later answers** at U. Some runs extend only to the first answer. All earlier archived contact books, stops and purchases match after changing the pair of clock readers. This is a new measurement on copies.

[Programs](RUN.md) · [G and the 24 permutations](MIX.md) · [Clock records](marks.json.gz) · [Reader](marks.py) · [Native acquisition](mark_native.py) · [Clock rule](../../SPEC.md#observer-notebooks-and-agreement)

## What C reads

Use the [same four openings and seven buyers](ORDERS.md#what-is-retained), with all source labels absent. Designate V and C as the two clock readers. V is 1998 and C is 2039 on Level 5. V is 65166 and C is 65183 on both bounded Level 202 traversals. Run both receiver priorities. A tick at a reader is one receipt on that reader's own book. A payment relays the largest credit of each reader that has reached its sender. For C the incoming record includes the latest delivered V credit. It can have passed through other observers.

Number C's receipts from B, starting at one. For the command ending at U's $k$th S intake ($k=2$ for the first command), stop on **C's $k$th receipt from B**.

* Let $x_k=1$ if C has already paid B at least $k$ times, zero otherwise. Keep $x_2$ after the first comparison.
* Read $m_k$, the V credit on C's peer clock at this receipt. Then
$$
 y_k=3k-2-x_2-m_k .
$$
This takes values zero and one. Even the parity of the new mark suffices given $x_2$ and $k$.

These two bits describe the input to the current command. To predict U's first two companion readings under passive service **after that command**, use this table. U checks for a payment from C in the uninterrupted group of receipts containing $P_{k+1}$ and then $S_{k+1}$ on its own book.

| Last command | First answer | Second answer |
|---|---|---|
| Free service R or F | $y_k$ | $x_k$ |
| T | $y_k$ | $1-x_k$ |
| L | $1-y_k$ | $x_k$ |
| J | $1-y_k$ | $1-x_k$ |
| Both caps with no replies K | 1 | 0 |
| Count control G | $1-x_k$ | $1-(x_k\oplus y_k)$ |

C needs the requested continuation. In particular J and G can have [the same prefixes](LATE.md) until the reply decision. The forecast uses no opening label, prior program, laboratory cut positions, other buyers' current reports or elapsed-time conversion. It is computed retrospectively on the records. Nothing here establishes that C delivered the prediction to U before the observation.

## Why the mark arrives

The [four-report derivation](ORDERS.md#derivation) gives the following balances at the opening of a command. V has $3-y_k$ available jobs and pays H first. C has no available job and next pays U or B according to $x_k=0$ or 1. In the first dispatch W always pays C once. Thus C pays B at the primary intake exactly for $x_k=1$. It has paid B once in each previous completed interval since enrollment, including the initial one. B pays C after the primary intake. C can therefore make the order comparison at that receipt alone.

Write $a$ for V's opening surplus and $d$ for its cumulative issue count at the first S cut. In opening order 1, 3, 14, 54 the pairs $(a,d)$ are $(3,3),(3,4),(2,2),(3,4)$. Thus $d-a=1-x_2$. V issues exactly three jobs in each complete subsequent interval. It spends $3-y_k$ in the first dispatch and $y_k$ in the second. The immediate replies issue no job at V. Conservation gives V's credit just before the first dispatch as
$$
 d+3(k-2)+(3-y_k)-a=3k-2-x_2-y_k.
$$

V pays H at this credit. H pays B in its next dispatch, and B pays C in the following one. All three payments carry forward the V mark by the [maximum rule](../../service.c). V can receive further credit in the meantime. Its next dispatch has no direct door to C and the new credit cannot go through a further relay before C's receipt from B. This is a statement about the order of services and local entries. The replay also reads V's credit at the actual issue to H and matches it against the new peer mark at C.

The two archives contain 648 and 1,200 command intervals. The last command of each run is followed by the registered passive test at U. Earlier commands are checked against the retained reports and the signed contacts, without assuming passive answers during the next command. The 936 successive increases of $m_k$ are 2, 3 and 4 credits in 234, 468 and 234 cases. Programs common to the two archives count once per replay in each. These are exhaustive comparisons in the specified panels, with no statistical independence assumed.

## What difference one tick makes

Take openings 1 and 3 in each of six panels. Compare FG, TG, LG and JG at the second command, so $k=3$. They realize all four inputs to G. In each quartet the complete unmarked prefixes of U,C,B before the replies agree exactly for equal $x_3$. Those of H,V,D,W agree exactly for equal $y_3$. Thus each of the two comparisons at fixed $x_3$ leaves C missing $y_3$. Even **all earlier delivered V marks** on C's book agree. The newly arriving mark differs by exactly one. With the same announced G, the second subsequent answer at U changes. This gives **24 matched comparisons** with a control that loses the distinction by withholding just that mark through the decision.

There is a consequence for a stationary interpretation. Work in a common time chart under test. Suppose the C reception date on these copies is fixed by its matched signed prefix and earlier marks, with a matched time origin. Suppose also that the V emission dates use the same strictly increasing calibration of the V credits at the specified departures. For one such comparison let $\tau>0$ be the difference between the two calibrated V dates. Then the total delays from V through H and B to C must differ by $\tau$ in magnitude. A common fixed delay misses at least one by $\tau/2$. If all three flight contributions match and only the two relay waits vary, at least one wait changes by $\tau/2$ or more. With an allowed difference $e$ in the C dates, the delay difference is at least $\max(0,\tau-e)$. No conversion to seconds is established here. The controls allow a preparation-dependent clock, variable waits or different flight times. They do not imply curvature.

## The two controllers

C's forecast does not certify that both controllers receive the information needed to act. There is a separate test on the original unmarked records, with no extra clock channel. Let $j=k$ if H's first issue is to B and $j=k-1$ otherwise.

* At H's $j$th payment to B the preceding entry on H's book is an issue exactly when $y_k=1$. Equivalently H received its $j$th payment from V before making its $(k-1)$th payment to V. This contact reaches B before B's $k$th payment to C. At that issue B can read $x_k$ as one plus its receipt count from C minus $k$.
* At C's $k$th payment to W the preceding entry on C's book is a receipt exactly when $x_k=1$. W can already read $y_k$ at its own $k$th external issue, by subtracting its receipt count from D from $k$.

Thus comparing one additional sign from each sender would suffice for B and W to decide their respective G permissions, equality of the bits and the value of $x_k$. These contact identities hold on all 1,848 intervals. In the twelve quartets above, the corresponding senders' version and credit at those issues agree across the alternatives that the recipient needs to separate. Even those two counts together with the recipient's unmarked book cannot substitute for the sign. Comparing the sender's preceding sign is a proposed additional delivery. The signed contact alone carries no such field. [A second placement](ENVELOPES.md) tests whether delivered clock marks can substitute for these two comparisons. A decision also leaves the [timing of a silent reply](MIX.md#how-much-timing-the-gate-needs) open.

## Replay

Run `python3 -IBS marks.py` in this directory. With the simulator dependencies run `python3 -IB mark_native.py`. The [acquisition](mark_native.py) puts V's triangle first in the compact array, moving both lanes together and remapping contacts, priorities and names. It designates C on the opposite lane. This changes the reader placement relative to the default pair. The spreading rule, openings, permissions and physical addresses are fixed. Both prior drivers expose the new clock tape after the run. It has no effect on the commands.

On every run the acquisition checks all fourteen signed books, all archived stop positions and all seven final bids against their respective earlier acquisitions. It keeps C's received marks in receipt order. Identical words on the same panel and opening in the two archives must have identical marks and share a copy. The uncompressed 39,495 bytes have SHA-256 `075009d23a03350c6714f07ecfdb7c5ac1eb7e369e1e875f3c50cd11dfe3f31c`.
