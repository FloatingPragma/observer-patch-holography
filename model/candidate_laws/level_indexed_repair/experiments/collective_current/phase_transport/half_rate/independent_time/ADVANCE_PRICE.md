# Same record at U, different price at D

**2a and 2b · OW-03 and OW-30.** U hears the same pulse, sees the same clock readings and receives the same payment. D can still need an extra grant. Two counts taken before the purchase and the dates of two grants predict the bills at C and D on **360 of 360** recorded purchases.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=capture) · [Native books](advance_price.json.gz) · [Reader](advance_price.py) · [Earlier purchase](CAPTURE.md) · [Delayed pulses](LATE_CAPTURE.md)

## The smallest comparison

On the first bounded Level 202 patch use opening 3, radius 25 and ordinary receipt priority. Launch twice, at X's receipts 15 and 18. After the free signal give V a single grant. Choose either U's eleventh receipt from S or U's twelfth from P. Make the same three-buyer purchase at the latter appointment. The laboratory controls the two appointments. U sends no instruction to V.

| Grant to V | V's issues before sale | Y's issues | D's bill | C's bill | U receives C's 37th issue as |
|---|---:|---:|---:|---:|---:|
| Late, at P12 | 36 | 35 | 1 | 0 | receipt 36 |
| Early, at S11 | 37 | 36 | 0 | 0 | receipt 36 |

Both copies have the grant by the appointment. **U's entire book through P12 agrees.** V's 37th issue reaches Y in time to let Y make its 36th payment to D. Comparing books at Y and D separates the copies. On copies allowed to clear without a purchase, every directed payment count agrees again. The price measures work available by a deadline.

## Predict the two prices

At the close of the S11 intake let $b$ be U's available units and $a$ be V's. Each observer starts with the opening units above one resident and adds receipts minus issues. U has issued 33 and starts with one spare. V has issued 34 and starts with three. The same V intake contains the eleventh receipt from its exterior neighbour O. Take $e_U,e_V$ equal to one for a grant already given at S11 and zero otherwise. Count $a,b$ before those grants.

* U next pays P, C and S in order, up to the [three-payment limit](../../../../../service.c). When $b+e_U$ reaches two, C receives the twelfth payment from U. C needs one new grant exactly when $b+e_U<2$.
* V next pays H, O and Y. At $a+e_V\ge3$ the third payment goes to Y. The other receipts in Y's intake suffice to reach issue 35. With the additional receipt from V Y also reaches 36 and pays D. D needs one new grant exactly when $a+e_V<3$.

The last step follows from the signed payments. On all **672** original purchases and **360** new ones, X needs nothing. The other two prices at $P_k$ are $k-N_{U\to C}$ and $k-N_{Y\to D}$, counting payments through the stop before purchase. To see this, fix the final number of issues at X, D and C to $3k,3k+2,3k+1$. Their initial doors then fix every internal payment total. Each ends with one resident. The only incoming payments from outside the three that vary at the stop are those two counts. X delivers $k$ payments to C and D delivers $k+1$ by the end. At D the exterior neighbour delivers $k$, C delivers $k$, and D began with two spare. Subtraction gives the prices. The [reader](advance_price.py) checks both ends, the refusals and the attained lower bounds. On the original unpurchased releases all five incoming link totals agree across launches at clearance within each mounting.

## Two tests and a limit

Use two bounded Level 202 placements, two receipt priorities, three preparation radii (23, 25, 26) and five plans (none, 15 alone, 18 alone, the pair 12 and 15, the pair 15 and 18). These 60 preparations repeat a design. Each has two V-only appointments and four combinations of U and V appointments with one grant each. Hold the launch, funding and buyers fixed within a comparison. No elapsed seconds or shared time origin are assumed.

1. **V only.** Giving the grant early saves one at D on **32 of 60** comparisons. At radii 23 and 25 it helps on 15 and both double launches. At radius 26 it helps on the reference and 18 instead. This reversal was predicted before acquisition. U's book through P12 matches in all 60 pairs.
2. **Both grants.** Moving U's grant forward saves one at C on **24 of 60** preparations at either date for V. The thresholds were predicted after the V test and before crossing the two dates. All six pairs of starting amounts occur. The eight readings through S11 remain available. There is a second effect when U already has two available units. Its third payment elicits another response from S. In those 36 preparations the early U grant moves the witness from receipt 36 to 37. The price at C is already zero.

Within each fixed funding, the native repeats compare holdings, doors, directed counts and debit and credit totals across dates after free clearance on the unpurchased copies. The bought copies restore the three buyers and match outgoing jobs by sender, recipient, door and sender ordinal. Other observers can distinguish the histories. Even in the [original test](CAPTURE.md), D's issue 17 can be Y's receipt 15 or 16. The new U comparison also changes U's own book.

The two counts give a local calibration for an additional job at a fixed date. A frequency read from U alone cannot determine this price across funding dates. The identification of a resting excitation and an energy that follows it independently of these advances remains open.

Run `python3 -IBS advance_price.py` here. Use `python3 -IB advance_price.py --native` for the native repeat and the whole-patch comparison. For each preparation the archive holds eleven books through S11, the grant positions, cuts, sale tickets, buyer and witness books and eleven unpurchased books through clearance.
