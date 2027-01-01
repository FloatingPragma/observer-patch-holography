# A funded idle interval reveals all 24 openings

**2a and 2b · 1 January 2027 · OW-03 calibration.** On both [mounts](README.md), P sees the same distribution of missing payment positions before and after two reversals. Yet when P inserts an idle operation between them, **12 of 24** individual positions change. The earlier count at P explains exactly which ones. Reading the positions of P and H together at three dates distinguishes every opening.

## Hold the contacts, orders and prices fixed

Use the previous opening with the 24 equally weighted surpluses at F, H always registered with Y and the same four-unit feedback at P. Keep the previously defined $(B,k,d)$, now read in four windows starting at 61, 85, 109 and 133. The local date at H counts receipts from P. P matches these by its receipts from H in the successive groups of three issues. In each window keep the positions of P's missing receipt from F and H's one increase of Y's mark on a receipt from P. Call them $r,c$ respectively, numbered from zero. Then $r=Bk$, $c=r+d$ modulo four and H's binary answer is $C=[c\ne0]$.

Use the [active command](README.md#what-p-can-reverse) A and the idle split I at 66, 90 and 114. Both put four units into F and Y together each time. I gives two to each. The split for A depends on P's earlier receipts only. Reserve twelve units per recipient, release each remainder after 138 and settle. Thus the funding per gate, the final totals per recipient and the local windows agree. The intermediate payments to each arm can differ. Reversing a displayed response does not erase the funding history.

These predictions were fixed before the extra runs.

| Command order | Prediction for 133 | P 662994, H 662999 | P 1728332, H 1728345 |
|---|---|---:|---:|
| AAA | Return to the full triple at 85 | 24 of 24 | 24 of 24 |
| AAI | Return to the full triple at 61 | 24 of 24 | 24 of 24 |
| AIA | Position $r$ differs from 61 | 12 of 24 | 12 of 24 |
| AIA | H's binary answer differs from 61 | 8 of 24 | 4 of 24 |

The intervening idle keeps both visible positions from 85 through 109. B returns at 133 on every AIA run. Even the joint histogram of $(r,c)$ at 133 agrees with the one at 61. Pairing trials exposes the difference.

## Which memory survives?

Write $l=1+(\lfloor n/3\rfloor\bmod3)$ with $n$ P's count from F through group 36. A positive $r$ reveals its own $k$. At $r=0$ the controller uses the missing position 24 groups earlier, reverting to $l$ if that position was zero too.

Start at $B=1$. After A and then I, both the current and previous missing positions are zero. The last A must use $l$, so the final position is $l$ in place of the original $k$. For each $d$ the nine high openings cover all $(k,l)$ once. Six of them change position. At $d=2$ or 3, exactly four of the nine change whether the position equals $-d$ modulo four. At $d=0$ no high position can equal zero. The first placement has $d=2,3$ and the second $d=0,2$. Starting at $B=0$ keeps the label through the inserted interval because the previous high position is then visible before the last command.

The [replay](test_interval.py) checks these predictions from the funded histories. In fact the pairs of positions at 61, 85 and 133 yield **24 distinct words per placement**. For the high openings they reveal $(d,k,l)$, for the low ones $(d,k)$. The [twelve labels](RETURN.md) adequate for the consecutive reversals cannot predict the AIA continuation by themselves.

## Did H lose the earlier numbers?

No. The [earlier reports](earlier.py) compare the complete ordered operation words and all Y marks H receives up to each specified receipt from P. On matched openings AAI and AIA agree through 90 in 24 of 24 cases at each placement. At 109 the latest Y number differs on every copy. By 133 only 10 or 8 latest numbers differ, yet all 24 pairs of prefixes still differ. H alone distinguishes the 24 AIA openings by 133 on each mount.

On the second placement the 85 to 109 pair in AAI and the 109 to 133 pair in AIA even give identical counts (0,10,6,8) in order 00,01,10,11. They differ on individual copies. The [native append rule](../../../SPEC.md) keeps the earlier entries. The [consensus argument](../../../../../../paper/reality_as_consensus_protocol.tex#L1599-L1610) distinguishes a subsequent change in what an instrument displays from an operation on the original record. There is no command here that deletes a recorded fact.

## A sharp memory bound on this domain

Require the same detector program for every individual surplus, with no uncounted side information about which surplus was prepared. An effective description must predict the entire ordered word with certainty for each opening. Allow an arbitrary finite quantum preparation carrying the opening, an initially independent apparatus and arbitrary feedback from its subsequent readings. The whole fixed experiment induces a single POVM on that preparation. The effect for each of the 24 words has eigenvalue one on the support of its own preparation and annihilates the other 23 supports. Thus the input needs at least **24 orthogonal alternatives**. A classical label for each such word attains the bound for this observation, or a lookup by opening for all three programs. The bound covers the opening information available to the whole experiment, including any side memory at P. It is not a bound of 24 on the size of the transported object or on the memory still needed after the last reading.

In the minimum 24-dimensional realization those preparations are orthogonal rays. The uniform preparation average is the identity divided by 24. Its modular action is trivial. The earlier factor of three in the weights of the consecutive labels comes from retaining three high openings for each low one. Neither description forces a coherent phase. A detector given only the **pooled** distribution could sample that distribution with fresh randomness and would not face this lower bound.

## Replay

Run `python3 -IBS earlier.py` to check the retained prefixes and `python3 -IBS test_interval.py` to reconstruct every payment from the openings, including the adaptive splits, and check the [archive](interval.json.gz). There are 144 completed histories and **2,844,672** delivered payments. Even and odd surplus choices used opposite enumeration orders in the native acquisition. The independent replay uses a common local priority rule throughout. The [native acquisition](interval.py) with `python3 -IBu interval.py` repeats the runs, checks final stocks, hands and issue counts and compares every archived word and mark. These are follow-up preparations. A physical time unit, undriven phase, rest energy and amplitude interference remain open.
