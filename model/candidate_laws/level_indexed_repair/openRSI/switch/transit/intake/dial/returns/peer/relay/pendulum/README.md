# Counting payments between 77 and 106

**2a and 2b · bounded Level 202 · q97 · seed 1477.** At three matched stops 170 and 131 can compare how many receipts from a different pair lie in their respective payment histories. Count **both directions between 77 and 106**. On all 2,712 purchases the two observers obtain identical readings at the corresponding stops. The advances are three and then twelve or thirteen. No delay assumption enters these counts.

Those numbers agree with the [separate timing calculation](../PULSES.md) in units of an immediate round. That agreement gives a candidate clock to test. The readings alone do not establish equal physical duration per count.

[A local prediction at 170](LOCAL.md) · [Changing one grant separates the counts](../contact/README.md#changing-one-grant)

## What to read

Use the same purchases after 18’s lifetime receipt 57. Number both pulse trains at the purchase boundary. At 170 take receipts 2, 3 and 8 from 135. At 131 take receipts 1, 2 and 6 from 170. These are the actual endpoints of the three matched payments in the [pulse test](../PULSES.md#three-payments-before-the-return).

For each stop include the observer’s signed entries up to and including the receipt. For every included receipt, include the paying observer’s signed entries through the matching issue. Match by ordinal on the directed contact. Repeat until nothing changes. Each book contributes a prefix. A receipt reached along multiple paths counts once.

| Receipt at 170 | Receipt at 131 | Received at 77 from 106 | Received at 106 from 77 | Sum |
|---|---|---:|---:|---:|
| Second | First | 1 | 2 | 3 |
| Third | Second | 2 | 4 | 6 |
| Eighth, shorter class | Sixth | 7 | 11 | 18 |
| Eighth, longer class | Sixth | 7 | 12 | 19 |

For example, the last line means that at the eighth pulse 170 counts seven receipts in one direction and twelve in the other. At its sixth pulse 131 independently obtains the same pair. Neither observer counts its own credit in the sum. The two sets of receipts need no assigned order relative to each other.

## Which changes matter?

* Counting only receipts at 77 gives advances of one and five. Counting only those at 106 gives two and seven or two and eight. Neither gives the ratio of the paired counts.
* Counting issues in the same two prefixes gives four, then six or seven, then eighteen or nineteen. In every trial the ratio of the last gap to the first changes. A payment may have left a clock reader without its arrival being in the comparison yet.

We searched the 48 six- and seven-buyer books. For each working contact away from 131 and 170, add its two directional receipt counts with equal weights. Require a positive first advance and the ratio from the pulse test at 170 on every book. Only 77–106 passes in this family. We then checked this choice on the earlier books. These are retrospective tests on existing records.

| Extra buyers | Purchases | Second advance 12 | Second advance 13 |
|---:|---:|---:|---:|
| 2 | 198 | 0 | 198 |
| 3 | 660 | 3 | 657 |
| 4 | 1,485 | 27 | 1,458 |
| 5, selected | 321 | 30 | 291 |
| 6, selected | 24 | 6 | 18 |
| 7, selected | 24 | 6 | 18 |

All 72 shorter comparisons have 44, 50 and 71 among the extra buyers and conversely. The replay uses that list only to check the class after extracting the counts.

## What would make this a physical clock?

Suppose at each observer one increment of the paired count represents a constant duration over these two intervals. Allow different durations $a$ at 131 and $b$ at 170 in comparable units. Write $D_1,D_2,D_6$ for the three delays to 131 and $n$ for the second advance. Subtracting the dates gives

$$
D_2-D_1=3(a-b),\qquad D_6-D_2=n(a-b).
$$

Under that clock premise, equality of the first two delays predicts equality of the third. The equal count ratios alone allow a drift. An independent local timing measurement at 170 can distinguish $n/3$ from the value five for equally spaced receipts from 135, even when $n=12$ and 131's ratio agrees with its own regular pulse train.

## A comparison using delivered marks

The latest lifetime receipt of 106 in the payment past at 131 is 27, 31 and then 45 or 46. These three readings suffice on this menu with 106’s signed book. For a mark $m$, count its receipts from 77 after the cut through $m$. Add

$$
\left\lfloor\frac{m-25+1}{3}\right\rfloor.
$$

106 starts with one unit at 25 and issues cyclically to 139, 77 and 143. The expression counts every second issue in each group of three if all $m-25$ available units have been paid. Two additional facts are checked at these stops. The prefix already contains that many issues to 77, even if a different payment is pending. Every one of those issues has its receipt at 77 in the same past. These facts need checking before using this shortcut on another preparation.

Conversely, 170’s latest lifetime marks from 77 have the form $(53,57\text{ or }59,78\text{ or }80)$. Exactly $(53,59,78)$ identifies the shorter class. Thus the three readings at 170 predict whether 131 sees 45 or 46 at the last stop. Here the marks are reconstructed from signed entries. The counts can be compared after disclosure without assuming that either observer received a second live field.

Run `python3 -IBS compare.py` here. The [replay](compare.py) reads the existing books and uses no timing solver, handoff dates or service timestamps. A test of elapsed time still requires a separately calibrated reading. Variable delivery and handling can change physical intervals without changing these signed comparisons.
