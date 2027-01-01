# A return that misses the next payment

**2a and 2b · [Reply formula](ARMS.md) · [Books](four.json.gz) · [Finite proof and replay](four.py)**

Add one station to the Level 2 experiment. P pays A a second time **before P gets the first reply**. The total number of replies after clearing still follows the path formula. While the drive lasts the reading before each next payment has a different phase. P can use the difference to predict when A records two consecutive receipts without paying between them.

## What the records show

Keep T, P, A, B, C and D at 25, 2, 7, 0, 33 and 38. T has 600 extra units at opening. There is one resident everywhere, no other donor and no labels. Keep only the path contacts and send every other door to the collector. Start the paying doors at P, A, B, C, D and C respectively. P counts its own issues to A and the replies received at P from A. Match originals by directed ordinal on each contact.

On the first purchase the outward payments go A, B, C, D and the return goes C, B, A. While it travels, T continues paying P. The second payment from P reaches A in the same intake as B's return. A records B then P or P then B, depending on priority, followed by issues to P and a collector. With C initially aimed at B, P receives the first reply before paying A again. With D aimed at a collector the first trip ends there. The latter and the long trip give P the same answer to the question “Did a reply arrive before my second purchase?”

| First doors changed | Phase $p$ in the cleared formula | Purchases $m$ where one reply is missing before purchase $m+1$ |
|---|---:|---|
| None | 34 | 1, 56 |
| C pays B first | 36 | 14, 69 |
| D pays a collector first | 32 | 43 |

Both inlet orders give the same counts. All six books show 88 purchases and **34 replies after clearing**. These counts include the final trip.

## Why the total survives overlap

Consider only the arm beyond P, with P an absorber for replies. Given a finite number of entries, put them all at A first. A payment sequence from staggered arrivals is still legal since the earlier deposit never leaves a worker with less to spend at the same prefix. Any two complete legal sequences use each worker equally often. Otherwise stop at the first payment exceeding that worker's final count in the other sequence. It already made all those payments and has received at most as much, because each neighbour's first issues follow a fixed door order. The other sequence ended with no surplus, a contradiction. Exchange the sequences for the reverse inequality. When service batches several issues, order the independent senders arbitrarily.

Thus at any length the total after clearing agrees with the [one-at-a-time formula](ARMS.md). The same reasoning bounds the cumulative count before the next purchase from above. It does not date the missing reply.

## A finite correction for this four-station path

Suppose T pays P once at every eligible visit during the comparison. Let $F(m)$ be the replies on P's book immediately before its $(m+1)$st issue to A. For the stated door order, every choice of A through D's opening doors and $m\ge9$ in this interval gives

$$
F(m)=\left\lfloor\frac{21m+p-1}{55}\right\rfloor .
$$

The cleared total after $m$ entries has $p$ instead of $p-1$. The two differ exactly at $21m+p\equiv0\pmod {55}$. Then A receives from B and P in one intake. Elsewhere in this interval A takes only P's payment in that intake. The phase difference was found after the first comparison.

Here is the finite induction in [four.py](four.py).

1. Start after P's first issue to A. Its next door is the collector, A has one spare unit, and B through D and P have none. Enumerate all $3^4=81$ ready door lists at A through D. Until the next issue to A alternate the two lanes, adding T's payment to P on the A,C lane. There are at most three such visits because P cycles through three doors. Each reader spends at most two units per visit. Priority cannot change the counts.
2. At $m=9$ the cumulative count satisfies the displayed formula. Group the resulting ready doors and excess holdings immediately after purchase ten by $q=(p+21m)\bmod55$. There is exactly one configuration for each of 55 values. Some openings need the initial allowance. Thirteen have an earlier exception, the latest at $m=8$.
3. For each value of $q$ check that A has one extra unit plus one if $q=0$, with zero extras elsewhere. A spent its previous surplus at the preceding visit, so any second receipt is from B. Advancing to the next purchase returns the table entry at $q+21$ modulo 55. The number of replies in that advance is $\lfloor(((q-1)\bmod55)+21)/55\rfloor$. This proves the formula for every further step with that input.

The 600 units guarantee at least 200 full visits by T. Purchase 64 requires at most $1+3\cdot63=190$ such visits. Hence the 54 differences from $F(9)$ through $F(63)$ determine the phase by the [threshold argument](ARMS.md), with the correction of one. In the six finite records the corrected formula continues to agree through $m=87$. At purchases 65–88 it gives the recorded single or double intake at A in all **144 comparisons**, including both double intakes at purchase 70 on the shortened first trip. This is a retrospective check. No claim of a continuing full drive after depletion is needed.

Run `python3 -IBS four.py` for the finite proof and the original words. Run `python -IB four.py --native` with NumPy and a C compiler to regenerate the six books with both traversal orders. The correction is specific to this drive and door order. At other lengths the cleared total theorem still applies.
