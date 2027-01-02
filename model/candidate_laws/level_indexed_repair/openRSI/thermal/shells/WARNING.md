# How long can 23 predict both ends, and when can it warn them?

**2a and 2b · OW-27 and OW-26 · bounded Level 202 opening 1486.** Two readings at 23 predict a recurring comparison between 19 and 40. This works through **every balanced purchase of 20 units per donor or an integer multiple of it**. For arbitrary unequal purchases we give the exact common funding threshold for a specified number of comparisons. On a family where the forecast breaks, 23 can raise a warning one receipt before 40's own book reveals the difference.

[Original forecast](TWO_PLAN.md) · [New signed records and marks](warning.json.gz) · [Native acquisition](acquire_warning.py) · [Proof and replay](warning.py)

## Which observation is predicted?

Use command one, zero shift and route, thresholds 113 and 118, after first clearance. Admit integer amounts $X$ at 3 or 21 and $Y$ at 10 or 38 jointly. Keep both priorities separate. The forecast uses only the first payer and whether the eighth signed entry at 23 is a receipt. The observers count from this cut, each on their own book. A receipt carries the latest known receipt number from the opposite endpoint. An old mark before the cut does not count as a new arrival.

For $j=4,7,10,\ldots$ read the next bit $b$ in the repeating word below. The **joint comparison** requires both of these facts.

* At 40, receipt $j$ is the first to carry mark $j-2$ from 19.
* At 19, receipt $j+1+b$ is the first to carry mark $j$ from 40.

Both marks must equal the forecast exactly on first crossing. Missing either fails the comparison.

| Donors | First payer at 23 | Entry 8 | Delay word | Initial steps | Extra steps | Peak debits net of receipts through both parts |
|---|---|---|---|---:|---:|---|
| 3 and 10 | 10 | Issue | 0101 | 16 | 52 | 53 and 54 |
| 3 and 38 | 38 | Receipt | 1010 | 14 | 42 | 55 and 55 |
| 21 and 10 | 10 | Receipt | 1100 | 14 | 42 | 55 and 55 |
| 21 and 38 | 38 | Issue | 0000 | 18 | 52 | 54 and 56 |

Steps are alternating service operations used to prove the result. They have no interpretation as physical time. Both input bits at 23 are in the causal past of 40's second receipt. In two cases the eighth entry is itself the issue to 40. A report prepared strictly afterwards could go with the third payment instead. No extra message is present in the archive.

## Why 40 more units on each side add 12 receipts at each end

The [service rule](../../../service.c) spends at most three surplus units per visit, turns the next door once per issue and delivers in receiver priority order. A receiver takes componentwise maxima of the two known marks. Each endpoint updates its own component to its new receipt number. In this opening the ordinary transfer words have zero source masks. The replay uses the eight active books, the initial hands and marks in the archive, and the [local doors and slots](../standalone.py). It also checks all raw marks against the directed payments by matching every issue to its receipt.

Compare two finite computations for each table row and priority.

1. With 16 per donor run the initial steps. Each donor pays three on every visit. The maximum net spending at each is the last column less 40.
2. With 56 per donor run the initial and extra steps. Each donor again pays three on every visit. The maximum net spending is the last column.

At those two cuts the following facts hold exactly in [cycle](warning.py).

* The next active side, all next doors and all eight remaining balances coincide. Each cut ends with payments still running.
* Every known mark at every worker increases by 12, as do both endpoint receipt counts. The smaller counts are 3 at 19 and 4 at 40 for the first row, and 4 at each end otherwise.
* The inserted part adds 24 signed entries at each endpoint and 72 at 23, including 12 payments from 23 to 40. It realizes four joint comparisons. At both cuts the full endpoint prefixes obey the patterns below.

Increase either initial amount by any nonnegative integer in **both** computations. The corresponding donor was already paying its maximum. Only its unspent surplus at each cut changes, by that same integer. Thus for all $X,Y\ge16$ the continuation on $(X+40,Y+40)$ after the longer prefix is the continuation on $(X,Y)$ after the shorter one, with 12 added to both mark coordinates. All subsequent door choices are identical. Maxima and increments commute with this translation. Earlier entries remain in the books but do not drive another choice. This argument applies to the stated measurements, without identifying the two histories.

The calculation with amounts 16 and 56 is a finite proof of the recurrence for arbitrarily many repetitions in the integer rule. The native implementation has finite storage and counter limits. Only the listed native runs are observations from the executable.

## Equal purchases and the sharp unequal bound

**Equal amounts $X=Y=20m$ with $m\ge1$.** Each endpoint receives $6m$ times. All $2m-1$ comparisons through $j=6m-2$ hold. The entire signed book at 40 is independent of placement. It alternates receipts from 23 with the successive issue doors 2, 0, 1 repeated, numbering doors from zero. The raw opposite marks at 40 are $120,123,126,\ldots$ each repeated three times. At 19 the first raw mark is 121. Receipt 2 advances to raw 123, which is the new 40 mark 1. Thereafter the advances occur exactly on the indicated $j+1+b$, to raw $122+j$. Between advances the marks stay fixed. Its signed book alternates receipts from 8 with issue doors 1, 2, 0 repeated.

The bases 20 and 40 cover both residue classes. The replay checks both complete books at the bases and the two cuts of the recurrence. The extra part shifts the words by four comparisons, preserving their phase. When the smaller cut at 19 is at receipt 3 the next old reading at 4 translates to receipt 16 with 12 added to its mark. No untested boundary is needed. Induction gives the claim.

**Arbitrary amounts.** For every integer $k\ge1$ the least common lower bound on the two grants that guarantees the first $4k$ joint comparisons for every placement is

```math
X,Y\ \ge\ 40k+8 .
```

For $k=1$ the replay enumerates both grants from 48 through 60 independently, through the longer cut in the table. This is 1,352 checks including placements and priorities. All four comparisons have arrived. Whenever an amount is 60 that donor still pays three on every visit through the cut, including when the other amount is smaller. Capping each larger amount at 60 therefore preserves these readings. For larger k remove $k-1$ extra blocks, leaving both grants at least 48.

At 21 and 38, grants 56 and 47 give the first three comparisons but mark 13 reaches 19 on 15 instead of 14. Adding $40(k-1)$ to both gives a failure at $j=12k+1$ with the smaller grant exactly one below the bound. In the native example with **216 and 207**, the twentieth mark, 61, reaches 19 on 63 instead of 62. A placement known in advance can have a different threshold.

**Which side matters?** With both grants at least $40k+7$, failure occurs exactly at 21 and 38 with the right grant $Y=40k+7$, including a tie. At the base the replay also checks every pair with minimum 47 and maximum through 60, in both orders and priorities. It runs to clearance below 60. With a donor at 60 the original cut already decides the result and that donor remains saturated. In every failing case 19 still reads mark 10 on receipt 14. The same block removal gives the general case.

## Two readings without identifying a payer

For equal purchases of at least 40 per donor in the proved family, allow 23 to see only the signs of its entries. Read entry 8. If it is an issue, read 26. If it is a receipt, read 32.

| Entry 8 | Second reading | Delay word |
|---|---|---|
| Issue | Receipt at 26 | 0101 |
| Issue | Issue at 26 | 0000 |
| Receipt | Issue at 32 | 1010 |
| Receipt | Receipt at 32 | 1100 |

Entry 8 gives the first delay bit. It is known before the third payment to 40. The second reading is known before the seventh. Thus, with a supplied reporting channel, 40 could have the first bit before the first gap starts on receipt 4 and the rest of the pattern before the second gap ends on receipt 10. The entire first 31 signs still coincide on 3 and 38 versus 21 and 10. The proof checks the small bases and the longer cut, which covers the first 32 signs for every larger grant. The classifier and the warning below were derived after inspecting the signed books.

## A warning before the first changed mark

At 3 and 10, for any integer $k\ge0$, take $X\ge67+40k$ and $Y=20+40k$. As a control increase only Y by 40. Write $j=10+12k$.

At 23, after payment number $6,18,30,\ldots$ to 40, check whether a receipt from 38 occurs before the next issue to 10. Stop at the first yes. This uses only 23's local order. The **first yes** in the smaller purchase follows payment $j-4$. It is known before the next payment to 40, number $j-3$. In the control all checks through this one are negative.

| Reading | Smaller purchase | Control |
|---|---|---|
| Signed payments and opposite marks at 40 through receipt $j-3$ | Identical | Identical |
| Latest 19 mark at 40 on $j-2$ | $j-2$ | $j-5$ |
| Latest 19 mark at 40 on $j$ | $j+1$ | $j-2$ |
| First receipt of mark $j$ at 19 | $j+6$ | $j+1$ |

Thus 40 can first see a change **two receipts before the first failed joint comparison**. If a separate bit could travel with payment $j-3$, it could give one more receipt of notice. This is a prediction at 23. It does not assume any such bit was sent.

**The sign alone gives the warning too.** Starting with the first issue at 23, every third issue after it again pays 40. At each indicated check read the second signed entry after that payment. A receipt means yes and an issue means no. The next payment to 40 comes six entries later than the checked payment on yes, seven on no. The reader verifies these equivalent tests at the base and in the added block. Thus the warning needs no identification of an incoming payer.

**Proof.** Remove k common blocks. Since the remaining grants are at least 16 the recurrence applies. In each removed block the sixth payment to 40 and the following test lie inside that block in local order, with outcome no. Here the initial cut follows payment 4. Each insertion adds 12 payments. At the base the smaller right grant is 20. Check left amounts 67, 68 and 69 through receipt 16 at 19. The third pays three per visit throughout, so larger left grants agree. With 66 instead, 19 stops at 15. In the control with 60 on the right the long cut for 3 and 10 already proves all the required readings. The reader checks the first two comparisons in the smaller base and the first four in the control. Increasing both amounts by 40 preserves the difference and delays it by four comparisons. The left threshold is sharp for the stated return.

**New trials.** At $X=347$ compare $Y=300$ and 340. The warning follows payment 90. At 40 the first difference is on 92, with marks 92 and 89. At 19 mark 94 arrives on 100 and 95. Reducing X to 346 on the smaller purchase removes receipt 100. On the [earlier control](TWO_PLAN.md), $X=1820$ and $Y=780$, this predicts a warning after 234, the first change on 236 and failure at 238 with return on 244. The theorem's control there is $Y=820$. The equal 1,820 purchase also gives the displayed normal readings by the balanced result and the repeated negative checks.

## What this permits an observer to date

Consider the extra hypothesis that each new advance travels with a constant positive delay in each direction in common units, including any handling. Let $A_i,B_j$ be dates at 19 and 40 respectively. Write $d$ for the delay from 40 to 19 and $e$ for the reverse. In the equal family the advances require

```math
A_{j+1+b}=B_j+d,\qquad B_{j+3}=A_{j+1}+e
```

whenever all these receipts exist. Thus $B_{j+3}-B_j=d+e$ on an early return and is strictly smaller on a late one. For $m\ge3$ the first four complete gaps already have four distinct sets of maxima. Positive changes of units preserve these sets. Since 40's entire book is the same, a deterministic choice of dates from that book needs at least four different extra reports, or two bits in a fixed length code.

This requirement assumes **exactly constant delays, strictly increasing dates and no other information at 40**. At 19 the first two advances for $j=4,7$ already reveal the placement by receipt 9. The four pairs of early and late returns are distinct. Observer 19 needs no extra report to read them.

**Predicting a date before reading that receipt's mail.** Compare 3 and 10 against 21 and 38. The first different carried mark at 19 is at receipt 8. It cannot influence 40 along the matched payments until 40[10], the first receipt whose past includes 19[8]. If 40 commits dates using only its earlier signed entries, marks and copies of those two fields from 19 along the same paths, its dates at 4, 7 and 10 must agree between runs. This assumes a fixed reporting convention, with no information in waiting, routing or omissions. In both runs the gap from 4 to 7 fixes the delay sum. From 7 to 10 one run needs equality and the other strict inequality. Even unrestricted copies of the available prefixes from 19 cannot resolve this in advance.

**Sufficiency with a supplied report.** If 40 receives the two bits from 23 before receipt 4, they suffice in the equal family. For example take $d=e=4$, $A_1=B_1=0$ in the comparison chart. For $j=1,4,7,\ldots$ use $b=0$ at 1 and the forecast thereafter. Set

```math
B_{j+1}=B_j+1,\quad B_{j+2}=B_j+2,\quad B_{j+3}=B_j+8-b,\qquad
 A_{j+1+s}=B_j+4-b+s\quad(s=0,1,2).
```

Restrict the formulas to actual receipts. They give strictly increasing dates, satisfy the two advance equations and respect all older carried marks. They are an example of compatible labels. The material requirements for a clock, a stable delay, a light ray or a gravitational response remain open. In particular an observer's ability to classify the preparation after two reports does not establish the physical duration of a gap.

## Reproduction

Run `python3 -IBS warning.py` here. It checks the recurrence, finite boundaries and all 40 native trials, including both priorities. For fresh acquisition use `python -B acquire_warning.py` in the repository environment. The two worker traversals must give identical archives. The service calculation informed the choice of trials. The unbalanced example tests the extent of this forecast on the same law. Other initial commands, multiple payers on a side, interrupted service and added messages are outside this proof.
