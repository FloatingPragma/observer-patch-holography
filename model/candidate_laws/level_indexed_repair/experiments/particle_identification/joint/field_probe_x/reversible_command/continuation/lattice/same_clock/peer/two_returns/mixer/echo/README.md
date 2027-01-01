# Which payment changes a measured round trip?

[How Y measures the wait at F from its own incoming marks](pace/README.md)

[How much must a receipt clock vary, even if every payment can wait?](loop/README.md)

**2a and 2b · One payment rule predicts work and an echo.** On the [longer Level 202 releases](../LATER.md), H always counts three payments from P for the return via Y. Looking back along the same exchange, Y counts **two or three receipts** for the return via H. Which answer Y gets follows from the payments to two other observers. Moving a single grant tests that implication. Reversing the move later constrains the possible travel times even when the observers choose unrelated clock origins.

[Staged predictions](PLAN.md) · [One move](books.json.gz) · [Two opposite moves](double.json.gz) · [Independent replay](read.py)

## Read the exchange in both directions

Use the [same opening](../README.md#the-apparatus) and give P 56 units after 28. P and D both pay F, which also receives replies from Y. H and Y are the registered observers. No source labels are present. A carried mark identifies a prior receipt at the other observer.

1. H counts groups by its incoming payments from P. At the end of group q it first holds a report of Y receipt m. At m, Y had learned H's closing mark from q − 3. This is H's round trip in P contacts.
2. At Y look for the first receipt carrying at least H's closing mark from q. Subtract m. Call the difference R. This is Y's round trip in Y receipts.
3. Count how many of P and D are paid by F in group q. Call that number N. Each buyer can identify the payment in the intake following its own qth triple of issues on these saturated releases. Let G be any extra unit made available to F just before this group's response.

For these comparisons the two responses obey

$$R=4+G-N.$$

F receives two ordinary inputs and no reply from Y in this group. Its previous group already used Y's reply. It has two issues plus G, at most three. The issues go to distinct doors. Thus Y gets $2+G-N$ payments in q. Its first receipt after m came in q − 1. The first new receipt after q brings the returning mark. That gives one receipt on either side of q and proves the formula. The [reader](read.py) checks the endpoints, incoming marks and purchases. This argument requires the indicated traffic. In particular a payment after q that failed to carry the mark would invalidate the last step.

Across the 128 previously measured reports, 64 give R = 2 and 64 give R = 3. The formula was found on these records. There is also a purchase check on the 32 reports in groups 61–68. Take the increases in the fresh grants needed at P and D for 360 jobs. For P use the corresponding earlier purchase four complete periods back. Each increase is three minus all deposits. Add the two increases and the number of incoming payments from stations other than F, then subtract two. The result is R on all 32 comparisons. This check uses G = 0.

## Change the funding time once

At F give one extra unit just after its (q − 1)th receipt from P or just after its qth. The former makes G = 1 and the latter G = 0. F spends five units over the two groups either way. The same third payment moves across the boundary. Buy at P and D on separate copies immediately before, at and after q. Run each ordinary history through settlement.

| P | Opening | q | Earlier grant, R | Later grant, R | Who gains at q with the earlier grant? |
|---|---|---:|---:|---:|---|
| 662994 | FS | 65 | 3 | 3 | D saves one job |
| 662994 | VS | 66 | 3 | 2 | Y receives one earlier payment |
| 1728332 | FS | 66 | 3 | 2 | Y receives one earlier payment |
| 1728332 | VS | 68 | 3 | 3 | P saves one job |

All predictions hold. In the two savings cases the purchase difference is zero at both adjacent stops. In the two Y cases all purchase records agree. Every unmarked payment word outside F agrees through settlement, including Y's. H's complete registered record agrees. At Y only the H mark delivered on receipt 51 changes. For example Y 662980 receives H mark 134 instead of 137. It needs its next receipt to learn 137.

## Reverse the move and remove the clock origins

Repeat the q = 66 cases. Give seven further units at F after 69, restoring a full eight including the first extra unit. Move a second unit in the opposite direction around q = 82. The two histories now fund F after 65, 69, 82 or after 66, 69, 81. In each case the doses are 1, 7, 1. Again every unmarked payment word outside F agrees through settlement. So do all six paired purchases and the entire H register. The only changes in the H marks delivered to Y are these.

| Y | Receipt 51, first early / first late | Receipt 66, first early / first late |
|---|---|---|
| 662980 | 134 / 137 | 172 / 169 |
| 1727670 | 135 / 136 | 171 / 169 |

At the first placement, F 663005 pays Y51 at its operation 300 before receiving the 67th P payment at 301. It pays Y66 at 384 after receiving the 83rd P payment at 382. On the other release the corresponding operations are 302 after 300 and 382 before 383. Both orders reverse on the second placement too. D's payments to F give the same test.

Let $p_1,p_2$ be the proposed dates of P's 67th and 83rd **issues to F**, and $y_1,y_2$ the dates of Y's 51st and 66th receipts. Write $L_i$ for the sum of the delivery durations from P to F and F to Y for the two matched payments at comparison i. They need not form a single causal journey. If successive local operations at F have positive gaps, the first ordering gives $y_1-p_1<L_1$ and $y_2-p_2>L_2$. Subtraction gives

$$
(y_2-y_1)-(p_2-p_1)>L_2-L_1.
$$

The opposite ordering gives the strict reverse inequality on the other release. Thus **if the two routes have constant delivery times, Y's interval must be longer than P's on one release and shorter on the other**. Even allowing unequal route times, if their difference repeats, the two elapsed spans cannot both transfer unchanged. The proof applies separately with D as sender. With zero local gaps the inequalities can become weak.

This is a constraint on any joint description of the measurements. Origins cancel. A clock based solely on each reader's unmarked payment word cannot meet it with fixed flights. A clock using the incoming marks or a change in the delivery and waiting times can still account for the comparison. The test alone selects no metric and establishes no change in spatial separation.

## What if all receipts have one common duration?

A separate test on the original 16 longer releases allows arbitrary waits. Use actual receipt numbers at intake closes, including H's other payers. On the first FS release Y45 precedes H's close at credit 125, and H's close at 180 precedes Y66. Thus 21 Y credits enclose 55 H credits. Every release gives 54 or 55 inside 21. Even permitting half a tick of error at each end would give Y at most 22 common ticks and H at least 53. A common straight receipt rate fails on this preparation. The three P contacts on H's clock remain a valid count.

Run `python3 -IBS read.py` here and `python3 -IBS later.py` one directory up. The two checks cover the original returns and all 12 new releases. With the reference dependencies, `python -IBu acquire.py` regenerates both new archives in both enumeration orders. [Acquisition](acquire.py)
