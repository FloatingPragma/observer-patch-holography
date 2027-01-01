# Two exchanges move one reply with no new funding

**2a and 2b · Level 2 and bounded Level 202.** Two pairs of neighbours can each send one unit out and receive it back. Doing either alone leaves P’s record of H unchanged. Doing both moves **one** of H’s reports from 5 to 6. Each worker makes exactly the same ordered payments by settlement in all four cases. What changes is when it receives payments relative to the ones it makes.

[Native records](pairs.json.gz) · [Preparation](acquire.py) · [Budget test](cut.py) · [Budget records](cut.json.gz) · [Independent replay](check.py)

## Two local operations

Use the [previous opening](../README.md) with one extra neighbour R in place of C1’s collector. P is observer 0. H is 33 or 3. R is 129 or 19 respectively. Give P and H 1,024 extra units each, C1 one, M two and C3 two. Everyone keeps one resident. C1’s doors start in the order R, M, H. M’s start at C3, C1, collector. R and C3 first face back and then have two exits to collectors.

While other payments are held, the laboratory can run either or both of these funded operations.

* **Prepare** $x=1$ by paying M → C3 → M.
* **Probe** $y=1$ by paying C1 → R → C1.

Zero skips the corresponding operation. Each exchange uses the ordinary next doors, commits the actual receipts and restores both balances. No door is reset. The laboratory supplies the choice and holds. Release all stations to ordinary service with no further command or grant. All six interleavings of the two ordered pairs give identical books. The probe may come before the preparation.

H numbers its payments to P. In each group H counts replies from C1 before its next payment to P. P reads H’s credit on direct receipts. On separate identical releases P registers with M instead.

| Prepare | Probe | H’s first four C1 replies | H date on P’s third direct receipt | M date on that receipt | Further jobs at H before sending it |
|---|---|---|---:|---:|---:|
| No | No | 1010 | 5 | 1 | 1,023 |
| Yes | No | 1010 | 5 | 1 | 1,023 |
| No | Yes | 1010 | 5 | 2 | 1,023 |
| Yes | Yes | 1100 | 6 | 3 | 1,024 |

Without the probe both directions of **all six** tested registrations with P agree through settlement between preparations. Only M’s and C3’s ordinary books distinguish them. With the probe the two opportunities still contain exactly one reply. The H date differs on direct receipt three alone. At the next intake H can pay 1,022 jobs in every case.

## Why both exchanges matter

After release C1 pays R or M. C3 pays M once only if it skipped the preparation. M now has $3-x+y$ jobs. It pays at most three. It always pays C1. Its first door is C3 when $x=0$ and C1 otherwise.

At the following service C1 pays H and R, also paying M first if it did not probe. C3 pays back to M only when both exchanges occurred. Together with any unspent job this gives M exactly one job. Its next payee is C1 **only when both exchanges occurred**. C1’s next two doors are M and H. A regular payment from H buys the first job. M’s extra return buys the second. This gives the second reply bit $xy$. The next group gives $1-xy$.

There is a direct control. On separate copies just before release, let each station pay alone to refusal. Counts match, yet M’s first payee reveals $x$ and C1’s first payee reveals $y$. Those tickets suffice to predict the table. The choices cost zero, two or four payments before release. All releases with the original funding finish with **10,861 payments** including the preparation, with each worker’s ordered list of payees unchanged.

**What survives matching even the next doors?** At the end of the intake containing H’s fourth payment to P, all twelve stations now match across settings in available work, next door, receipt count and issue count. Later ordinary books match entry for entry. Given the same lanes and unconditioned commands this follows by induction on the next service. But at direct receipts four through nine P still reads **M3** with both exchanges and **M4** otherwise. The earlier reports have already differed. This is retained timing information, with no further difference in ordinary payments. At direct receipt ten P reads M6 in all cases.

## A frequency, an echo and a work threshold

During full service let $n$ count H purchases over which the four branch stations return to the same available jobs and next doors. Let $a,m,l,r$ count complete three-payment turns at C1, M, C3 and R. Paying and receiving equally requires

$$
3a=n+m+r,\quad 3m=a+l,\quad 3l=m,\quad 3r=a.
$$

The least positive integer solution is $(n,a,m,l,r)=(55,24,9,3,8)$. These equations alone allow longer multiples. The replay verifies the return from purchase 4 to 59. The 24 replies in 55 groups also exclude any shorter repeated binary word since 24 and 55 are coprime. P’s two other branches and H’s D branch each give three returns every eight groups.

In 440 purchases P therefore receives $440+2(55)(3)=770$ times. H receives $440+55(3)+8(24)=797$ times. M receives $8(3)(9)=216$ times. H pays $3(440)$ jobs, so it must lose **523 available jobs**. No rate was fitted to H’s balance.

* At the tenth direct receipt P reads H19. M6 carries P12 back to P18. One joint cycle later the predicted readings are **H816 and M222 carrying P782 back to P788**. The replay checks the reverse record at M and the first arrival of the named stamp at P. Both intervals include all handling.
* Before H makes payment $j$ to P, its remaining jobs under uninterrupted full service are $F+r_j-3(j-1)$ for opening surplus $F$ and H report $r_j$. To fund all three payments up to and including group 450 requires $F\ge\max_{j\le450}(3j-r_j)=534$.
* In a follow-up using **534**, stopped copies at P’s tenth and 450th issues to H give **526 and 3** jobs. At **533** they give **525 and 2**. The first shortfall is already at group 449 where H has only two jobs. It pays P and C1 and defers D. At the next comparison its two available jobs go to D then P. P reads **H815** yet still hears **M222 at P788**. The lower budget breaks the common full-service prediction while preserving that echo.

The opening and doors were selected in a search. The budget comparison followed the initial run. The common period and cost apply to this funded apparatus. A three-door calculation accounts for the entire contrast, including the order-sensitive report. Equal counts do not prove equal quantum probabilities. Proper time, propagation apart from waiting, autonomous oscillation and an independent physical energy reading remain open.

Run `python3 -IBS check.py` for the four placements and priorities combined, 16 ordinary runs and 32 changed budgets. Run `python3 -IBu acquire.py` and `python3 -IBu cut.py` with NumPy and a C compiler for native verification. The acquisition repeats both traversal orders and uses stopped copies for the work measurements.
