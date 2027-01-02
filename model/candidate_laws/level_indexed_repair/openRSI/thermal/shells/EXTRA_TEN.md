# How can 19 and 40 detect the extra unit at 10?

**2a and 2b · bounded Level 202 opening 1486.** On the balanced purchases below, 19 and 40 together cannot tell from their own complete signed books and carried receipt marks whether 10 received a further unit. Observer 23 can tell by the **sign of entry 12**. The distinction changes the [three-clock delay test](TEN_DELAYS.md). There is also a way to uncover it without requesting a report. Give one unit each to 23 and 10 at the next clearance. **19 then reads different marks on its first new receipt**, with exactly the same signed entries.

[Native records](extra_ten.json.gz) · [Acquisition](acquire_extra_ten.py) · [Independent replay](extra_ten.py) · [Original comparison](TRIADS.md)

## What each observer can read

At the first clearance of command one, zero shift and route, thresholds 113 and 118, give $N$ units to 21 and $N$ to 38. In the other trial give **one more unit to 10 in the same batch**. Let the payments clear. Count entries locally from one after the grant, including both issues and receipts. At 19 keep the raw 40 mark on each receipt, and at 40 the raw 19 mark. The cuts are supplied by the experiment. There is no elapsed time assigned to a clearance.

The native comparisons use $N=40,60,80,100,120$, ordinary and reversed receipt priority, and both worker traversals. The table gives first differences for these native sizes starting at 40. The extension to 20 below concerns the endpoint tests and the sign at 23. In the table $+v$ means a receipt from $v$, $-v$ an issue to $v$, and C an issue to a collector. Each arrow goes from plain to extra. The last column ignores all labels and sees only issue or receipt.

| Observer | Ordinary priority | Reversed priority | First sign change in either priority |
|---|---|---|---:|
| 19 | identical | identical | none |
| 8 | 5, $+21\to+3$ | 6, $-3\to+3$ | 6 |
| 21 | identical | identical | none |
| 38 | 58, C to $+23$ | 57, $+21\to+23$ | 58 |
| 23 | 11, $+38\to+10$ | 12, $-38\to+10$ | 12 |
| 10 | 1, $+23$ to C | 1, $+23$ to C | 1 |
| 3 | 1, $+8\to+10$ | 1, $+8\to+10$ | 10 |
| 40 | identical | identical | none |

Only 10 changes its length, by one entry. The marks at both ends agree through all $3N/10$ receipts each. The comparison keeps even the two collector doors distinct. Observer 10 also knows its grant directly.

At 23, entry 12 is an issue in the plain trial and a receipt in the other. Equivalently, count the receipts preceding the sixth issue. There are six or seven respectively. This works with the priority unknown, without reading a payer or timing entries within an intake.

Which endpoint readings could have received a report of that sign? Match issues and receipts in order on each directed link. Propagate the greatest **signed entry number** of 23 along the matches and local orders by maxima. At the first three receipts of 40 these numbers are $(2,8,15)$ plain and $(2,8,14)$ extra. At the first four receipts of 19 they are $(0,6,6,18)$ and $(0,6,6,16)$. Thus receipt 3 of 40 and receipt 4 of 19 are the first with entry 12 in their respective pasts. This reconstruction uses the eight books. Neither end carries that entry number or the sign as a native mark.

## How little further funding suffices?

After the purchase clears, fork each trial and admit **one further batch**, the same in each fork being compared. Restart the local entry and receipt counts. Require a change at a posting present in **both** trials, either a signed entry or its carried mark. A book that simply ends earlier cannot be distinguished by that fact alone without a stopping signal.

Write $L=120+3N/10$. Each observer can recover this reference locally. It is the final mark at 19 before the new batch, or the final mark at 40 plus three. Each row gives a least total grant for the requested distinction. Repeated numbers in the batch give multiple units to that observer. The first three rows allow funding anywhere in the eight books. The last two restrict all funding to the named reader.

| Who can tell | Batch | Units | Reading, plain to extra |
|---|---|---:|---|
| 19 | 23, 10 | 2 | Receipt 1 at 19 carries $L+3\to L$ |
| 40 | 19, 8, 10, 10 | 4 | Receipt 1 at 40 carries $L+2\to L$ |
| Both individually | 19, 21, 21, 23, 10 | 5 | Receipt 1 at 19 carries $L+3\to L$ and receipt 2 at 40 carries $L+2\to L$ |
| 19, self-funded | 27 at 19 | 27 | Entry 35 at 19 changes from issue to receipt |
| 40, self-funded | 17 at 40 | 17 | Entry 21 at 40 changes from issue to receipt |

In particular, the two-unit test asks 19 whether its previous mark advances by three or stays fixed. In the first three rows both endpoints keep the same signed entries in the two trials. In the self-funded rows the reader keeps the same list of receipt marks. With a supplied signal of clearance a **single** unit at 10 suffices for 19. There are no new entries at 19 in the plain branch, a receipt and issue in the other.

For $N=40,60,80,\ldots$, the two-unit and five-unit tests allow 19 to select between the two prior [delay constraints](TEN_DELAYS.md) using subsequent native readings. This is a discriminator within a specified pair of preparations. Other histories could share the same answer. The grants and the clearance cuts are external. No clock rate, duration or energy per unit follows from the test. On all twenty native books, [equal and unequal receipt intervals at 40](RELAY_MARK.md) fit both purchases. Take the mark price zero and then positive. The [six constant delays](TEN_DELAYS.md#two-intervals-at-40-test-six-constant-delays) make an additional, testable prediction.

## Why the tests apply at every positive multiple of 20

The [service proof](warning.py) uses the active side, the next issue door and spendable balance at each observer, both carried counts and both endpoint receipt counts. A service step here computes one side's issues and the other side's receipts. Its index is used only to prove a recurrence.

For **each** priority and choice of extra unit, compare $N=13$ after 13 steps with $N=33$ after 39. Both donors spend three at every visit through those cuts. Their peak net spending is $(10,13)$ and $(30,33)$ respectively. At the two cuts, within each choice, the active side, all next doors and all remaining balances agree. Every known count increases by six. Each end has three receipts versus nine and six entries versus eighteen. The full endpoint prefixes at either cut agree across the two choices of extra unit. Entry 12 of 23 has its distinguishing sign by the shorter cut.

Increasing the two amounts by the same surplus in both computations leaves every issue through the cuts unchanged because the donors spent the maximum on every visit. The surplus remains in the two balances. Thus, for all $N\ge13$, replacing $N$ by $N+20$ inserts a prefix extension common at the endpoints and translates the remaining marks by six. Indeed the subsequent choices and transfers agree step by step, and maxima and increments commute with that translation. At clearance the native service takes two empty steps, preserving the next side. The same induction therefore applies to any one identical further batch. The two branches need never coincide with each other internally.

At $N=20$ the replay tests all 494 nonempty multisets of up to four grants on eight observers for each priority. None beats the corresponding minima in the first three rows. It tests each smaller positive self-funded amount for the last two. All five witnesses and the single-unit control are checked at the base. By the recurrence their distinctions and the lower bounds hold for every positive multiple of 20 under this service rule.

## Where the original equivalence breaks

The same recurrence gives an exact control for every positive integer $N$ in the two initial purchases. Check the cases 1 through 32, then add blocks of 20 starting from 13 through 32. The only changes in the original endpoint readings are as follows.

| Remainder of $N$ modulo 20 | What changes with the extra unit |
|---|---|
| 3, 4, 11, 12, 17, 18 | 40 gains a final receipt and issue. All earlier marks agree. |
| 6, 7 with $N\ge26$ | Only the last mark at 19 increases by three. |
| 8 | Only the last mark at 40 increases by three. |
| All other cases, including $N=6,7$ | Both full signed books and both lists of marks agree. |

**Replay.** Run `python3 -IBS extra_ten.py` in this directory. The archive has two sections for the initial purchases and the six separate continuations. Both retain all eight signed books and both raw mark lists. The reader reproduces the 20 initial purchases and 120 continuations and checks the causal marks from the payment matches. The plain purchases through 80 agree with [the earlier archive](warning.json.gz). With the native dependencies installed, `python3 -B acquire_extra_ten.py` checks both traversals against the archive. The cases outside the native sample and the minimality checks are deductions using integer service. The executable has finite counters and storage.
