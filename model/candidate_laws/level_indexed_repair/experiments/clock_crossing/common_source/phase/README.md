# Can the other workers recover a missing receipt count?

**Level-indexed repair v0.1 · 1, 2a and 2b · Complete Levels 0 and 1.** The final law remains open. After two simultaneous grants, withhold one worker's book including its last payment door. At **97,306** receipts the last doors of the other workers and the two launch addresses gave the exact number of receipts from each payer. In 2,821 cases more than one door at the missing worker passed the balance test. The incoming counts still agreed.

The laboratory identifies the receiving worker and selects the past of the receipt. The reader gets neither the index of the receipt nor a time from the service. This is a reconstruction on matched books. An isolated worker has no such panel. A [second test](POOLED.md) uses differences between two reports, even with their order hidden. [Three local ratios per observer](PRICES.md) test a conversion from counts to proposed durations.

## 1 · What is left after discarding complete turns?

Use [the signed books](books.py) from a stock-four opening through clearance. Each worker has one unit. Enrol the doors and their neighbours, checking all three directions against the opening. Use the working adjacency $A$ and put $L=3I-A$. A ticket to collection has no working addressee. The [static survey](../survey/OPERATOR.md) gives the same working contacts on Level 0. We supply the address chart, opening and prepared grants.

For any cut closed under local order and matching, write the number of issues at worker $i$ as $3q_i+r_i$ with $0\le r_i<3$. The advance of its last door modulo three gives $r_i$. Trace just the first $r_i$ payments after the opening door, adding one at each payer and subtracting one at each working addressee. Call this vector $b$. Every full turn adds a column of $L$, since working contacts are reciprocal. Thus

$$
 g-y=Lq+b,\qquad q=J(g-y-b),\qquad J=L^{-1}.
$$

Here $g$ counts grants. At each worker $y$ includes surplus above the cleared unit **and** tickets issued to it whose receipts lie outside the cut. This convention follows by counting both ends. With two simultaneous grants both are available from the start. The cut may leave one or both unspent.

The [reader](reader.py) checks $L(DJ)=DI$ in integers for $D=6480$ and $370493323200$ respectively. For each station take its column in rows 2, 5 and 14 on Level 0 or rows 0, 1 and 2 on Level 1, reducing modulo one. Call this triple $h(i)$. Use $h=0$ at collection. Enumerating all unordered pairs, with repetitions and collection allowed, gives 780 different sums for 39 choices and 12,720 for 159. Each pair of individual inverse rows fails this separation on Level 0. This test leaves arbitrary combinations of rows open.

Taking the same three rows of $Jb$ modulo one gives the difference between the sums at $g$ and $y$. With known grants this identifies up to two outstanding units. At clearance it identifies up to two hidden grants. For one unit on the move, the difference identifies both endpoints except at zero. Indeed $h(s)-h(t)=h(u)-h(v)$ requires identical unordered pairs $(s,v)$ and $(u,t)$. A return hides the common endpoint but still fixes $g-y=0$. Given $g-y$ and all last doors, the second equation gives the full turns, and hence the count on each directed contact. The three residues locate the units. Counting also uses the integral readings from the panel.

## 2a · Why the receiver can hide its own door

Select the least past ending at a receipt at $u$. Its last event leaves a unit there. Every issue to $u$ in this past has arrived, for any number of grants under the service rule. Each book respects exchange order. Issues are booked at the receiving end in their own exchange, in order on each directed contact. An incoming payment can be forwarded only in a later exchange.

Suppose a ticket to $u$ in the past were still pending. Follow a causal path from its issue to the selected receipt. The first step off the payer's book must use a later issue, since the pending receipt is outside the past. If that issue also pays $u$, contact order puts the pending receipt first. If it pays another worker, reaching $u$ requires at least one later exchange. The pending ticket would already have arrived. This argument would fail if an indirect reply could overtake the direct payment. The [replay](verify.py) checks for pending tickets at the selected receiving cuts.

With one grant and both endpoints supplied, trying the three last doors at $u$ gives one solution. An extra step to $v$ shifts the residue by $h(u)-h(v)\ne0$, even across the end of a turn. With two grants a second door may fit. Order the two choices so the second advances one step from the first, paying $v$. Let the other outstanding sites in the two fits be $x$ and $x'$, allowing collection. Subtraction gives

$$
 h(x)-h(x')=h(u)-h(v).
$$

Thus $x=u$ and $x'=v$. With $e_v=0$ at collection, the change in $g-y$ is $e_u-e_v$. This is precisely the change in $b$, less a full column correction in $b$ if the step wraps. Only $q_u$ can change. Every ticket **into** $u$ is therefore fixed. Discard a proposed door whenever its implied $q_u$ is negative. The remaining fits are algebraic possibilities. Realizing a fit by a complete service is a separate question. This proves the common credit reading even when the missing door stays ambiguous.

## 2b · Measurements, controls and limits

The [first plan](PLAN.md) preceded the openings with seeds 63457 and 63458. The [second plan](WITHHOLD.md) preceded seeds 63459 and 63460. Each uses placement 1 and both intake priorities. Opposite traversals of each service gave identical original words. Counts below include both priorities once. The receiver masking on the first two-grant books was added after those books were read.

| Comparison | Level 0 | Level 1 |
|---|---:|---:|
| Cleared one or two grant trials with launch and all counts recovered | 1,558 | 408 |
| Single receipts reconstructed | 2,286 | 32,784 |
| Returns hiding the launch identity | 128 | 604 |
| First and last cuts on the earlier pairs, counting a shared cut once | 68,434 | 20,848 |
| Fresh two-grant receipts with receiver withheld | 2,034 | 95,272 |
| Fresh cuts with several possible doors | 128 | 2,693 |
| Adjacent intervals checked on the fresh pairs | 1,220 | 76,278 |
| Changes of payer at equal credit across priorities | 10 | 224 |

The initial residue check left 2,885 fresh cuts with several fits. Requiring a nonnegative number of turns at the receiver removed seven candidates on Level 0 and 57 on Level 1. All recovered incoming counts stayed unchanged. There were no count discrepancies. These are exhaustive comparisons **within** the listed runs and share many payments. Across the two priorities the 48,653 paired positions include 117 with different panels of last doors. Three grants at 0 and one at each of its neighbours give identical final doors. The former adds one complete turn at 0 and one receipt at each neighbour. Thus unknown grants of size three can defeat even the full panel.

On each single release, price the first directed working contact twice on every crossing and all others once. The same panel recovers its multiplicity. Relative to unit costs this changes 718 ratios of consecutive return intervals. Nothing in this count experiment fixes the physical cost or gives a rest energy. A surviving surplus has yet to meet the particle tests. No OpenWave standing changes.

## Replay

Run `python -IBS verify.py`, `python -IBS withheld.py`, `python -IBS flights.py` and `python -IBS conversion.py` here. With the [native prerequisites](../README.md) run `python -IB acquire.py` and `python -IB acquire.py --withheld` to reproduce the four archives in both work orders. The [verification code](verify.py) pins SHA-256 on the decompressed bytes, checks opening addresses and checks the payer, direction, ordinal and carried label against the receiver. The [second replay](withheld.py) scores every receipt on the two fresh openings.
