# How much must 186 remember to tell time?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observer 186 has exactly the same 29 signed entries in five preparations, including the entries before the purchase. At its tenth receipt a single delivered report from 131 distinguishes all five. With repeatable delays between intake closes, **three dates on 186’s own clock predict five disjoint answers**. All the duration readings remain to be measured independently.

Consider a clock whose date can only increase or stay fixed when any one delivered count increases, with its other inputs fixed. It reads its own credit and a fixed number of consecutive snapshots of the latest counts. On these records **six snapshots are necessary and sufficient** if each preparation may use its own scale and origin. The minimum is **eight** if the clock reports directly in units of the same local reference interval from the same reference credit. These are bounds on this particular kind of clock. A saved bit, an internal counter or a different rule for processing reports can have a different cost.

[Preparation and comparison at 110](../../CLOCK.md#what-was-measured) · [Eight registrations](pairs.json) · [Timing sums](sums.json.gz) · [Check](check.py) · [Three later returns](TRANSFER.md)

## A prediction made before the interval starts

Use moved A, its three one-unit additions and moved B after 18’s lifetime receipt 57. Use both priorities at 27. Number 186’s receipts by lifetime credit. At each receipt read the latest credit of 131 delivered along any chain of payments. Write $[i,j]$ for an elapsed interval at 186, $R=[7,8]$, $X=[5,11]$, $Y=[11,13]$. The last column uses the independent ratio $\gamma=[28,29]_{110}/[21,22]_{110}$.

| Purchase | Mark at 10 | Mark at 11 | $X/R$ | $Y/R$ | $Y/X$ | $\gamma$ |
|---|---:|---:|---:|---:|---:|---:|
| A | 55 | 55 | 33 | 37 | 37/33 | 39 |
| +0 | 58 | 58 | 32 | 25 | 25/32 | 27 |
| +5 | 57 | 60 | 33 | 25 | 25/33 | 28 |
| +14 | 59 | 59 | 32 | 29 | 29/32 | 31 |
| B | 56 | 56 | 33 | $(32,35)$ | $(32/33,35/33)$ | $(34,37)$ |

**The marks were measured.** We chose the registration after inspecting payment ancestry and wrote down the two predicted columns before running it. Both service traversals and both priorities reproduced the columns and all the earlier signed books. Through receipt 9 no single source’s latest delivered credit identifies the preparation. At 10 the possible sources are 12, 25, 98 and 131. At 11 they are 14, 127, 131 and 164. From 12 through 15 none can do it alone. These lists count all sources in the causal histories, including readers outside 186’s direct registration lane. A stored value from 10 still works at 15.

**The ratios are conditional predictions.** Use [the resident payment equations](../../README.md#which-comparisons-are-available) with a positive repeatable delay per directed contact within each purchase, strict local order and constant positive conversions between local units. No delay has to transfer between purchases. No delay involving a newly occupied reader is needed for this table. The signed equations give $R=d_{0,5}+d_{5,0}$ in comparable units and the displayed $X/R$. They give $\gamma=Y/R+2$ except on +5 where the increment is three. On B the two strict identities are

$$
Y+[161,162]_3=35R,\qquad Y-[25,26]_1-[32,33]_2=32R .
$$

Thus $Y/X$ identifies the purchase and gives $\gamma$, including its value within the open band on B. The disclosure of 131’s credit at 186[10] precedes 110[28] in the matched order. The close 110[28] is outside the causal past of 186[13], and 186[13] precedes 110[29]. No date from a scheduler enters this comparison. Using one equal increment per receipt gives $Y/X=1/3$ on every trial.

### How much variation can the prediction tolerate?

Let $n,m$ be the denominators and numerators printed in the $Y/X$ column, with the two endpoint choices for B. Each list of signed payments in [the archive](sums.json.gz) sums to zero weight on every directed contact. After division by its listed denominator, the coefficients on the individual closes leave $nY-mX$, with the corresponding added or subtracted gaps above multiplied by $n$ on B. The sum of absolute weights after division is below $286n$ for each proof. Linear optimization found the lists. Integer arithmetic checks them against both priorities.

Allow the delays on any one directed contact to span at most $\epsilon X$ in a trial. Subtract the midpoint on that contact. The residual in each identity has magnitude below $143n\epsilon X$ for positive $\epsilon$. Each ratio band therefore widens by at most $143\epsilon$ on each side. The smallest separation is $25/1056$ between +0 and +5. Even $\epsilon=1/25000$ and an additional absolute error of $1/200$ in the ratio leave all five bands disjoint. These are sufficient tolerances. We have no independent measurement of that stability.

## Which information can a clock use?

At 186’s credit $i$ let $M_u(i)$ be the latest credit of $u$ that has reached 186. Use zero if nothing has arrived. Give a single fixed function the credit $i$ and the counts $M_u(i-r)$ for $0\le r<k$, padding missing snapshots with zero. Each source is aligned by lag from the current receipt. The function must be nondecreasing in every coordinate, and dates must increase strictly along each book. It has no preparation label or separate memory. The lower bounds even allow the full vector of reconstructed counts at each lag.

**One interval already needs three snapshots.** The full vectors on A and +14 coincide through credit 8. At 10 and 11 every component on +14 is at least its value on A. With one or two snapshots the estimated $X/R$ on +14 must therefore be at least its value on A. The required values are 32 and 33. The least possible maximum absolute error for this ratio alone is $1/2$. For example $i+(53/2)\mathbf 1_{\{M_7(i)\ge150\}}$ gives 32.5 throughout. With three snapshots the following fitted rule reaches the five exact values

$$
i+25\mathbf 1_{\{M_7(i)\ge150\}}
 +\mathbf 1_{\{M_7(i-2)\ge152\}}
 +\mathbf 1_{\{M_7(i-2)\ge116\}} .
$$

Its separate prediction for $[4,5]/R$ fails. All five books require five.

### The complete set of 13 dates

For the rest of the test require every date at 186 from 3 through 15 to agree with some strict solution of the payment equations. The lower bounds use the residents alone. They also hold on the [expanded comparison](../EDGE.md). The attaining solutions satisfy the expanded equations.

**Scale and origin free.** A and +5 have identical reports through credit 6. Their output dates at 4 and 5 must agree. For the last five snapshots at A[14], every input is at most its counterpart at +5[15]. A window of at most five would give

$$
\frac{[5,14]_{\rm A}}{[4,5]_{\rm A}}\le
\frac{[5,15]_{+5}}{[4,5]_{+5}} .
$$

Instead the first ratio exceeds 25 and the second is below $96/5$. To see this, put $z=(d_{110,83}+d_{83,110})/R-1>-1$, and let $h=[13,14]_{145}/R>0$ separately in each trial. The signed equations give $[5,14]/R=126+z$ on A and $[5,15]/R=96-h$ on +5.

**Reference fixed.** Require every clock to give zero at credit 7 and one at credit 8. On B the equations give $[7,14]/R=106+z+s+h>103$, where $s=\gamma-36>-2$. On +14 they give $[7,15]/R=82$. Every component in the last seven snapshots at B[14] is at most its counterpart at +14[15]. Eight snapshots are needed.

**Which sources can break the ordering?** A source qualifies if at some equal lag its delivered count is larger on the left than on the right. In each row the left date must exceed the right date under the fixed reference. The third row uses $[7,14]/R=111+z+h$ on A. For the first two rows the earlier matching reports make the two dates at credit 5 equal for any proposed function.

| Left | Right | Qualifying sources at width 8 or 9 |
|---|---|---|
| A[11] | +14[11] | 7, 14, 18, 31, 35, 46, 71 |
| A[14] | +5[15] | 10, 12, 25, 42, 44, 67, 94 |
| A[14] | +14[15] | 172 |
| B[14] | +14[15] | 69 |

The first three lists stay unchanged even with the entire lagged history. In particular **172 is indispensable**, even with free units and origins. The reports on A and +14 coincide through 8 and the mark of 172 at the two endpoints is 29 versus 28. At least four sources are needed at widths 8 and 9 for a normalized clock, and three at any greater width.

### Strict assignments and a single rule attaining each bound

Take equal directed delays $R/2$. The replay constructs all dates, including issues and receipts, verifies strict order, and reads the following times $t$ in rounds from 186[3]. The same assignment is available on the unextended books regardless of whether the [later returns](../fork/README.md) transfer.

| Trial | Credits 3 to 10 | Credits 11 to 15 |
|---|---|---|
| A | 0, 1, 6, 8, 20, 21, 32, 36 | 39, 42, 76, 132, 135 |
| +0 | same | 38, 41, 63, 92, 95 |
| +5 | same | 39, 41, 64, 98, 101 |
| +14 | same | 38, 40, 67, 99, 102 |
| B | same | 39, 42, 73, 127, 130 |

For six snapshots use sources 7, 25, 67, 69 and 172. Assign target values $T=28t$ except on B where $T=23t-69$. These conversions choose one representative for each trial in the proof of existence. For eight snapshots use 7, 67, 69 and 172 with $T=t-20$ throughout. For ten use just 7, 67 and 172 with the same targets. Ignore older snapshots at intermediate or larger widths.

For each choice take the 65 inputs with those targets. Whenever one input is componentwise at most another, the replay verifies the same order of $20T-i$. At a new input take the maximum of $20T-i$ over all stored inputs below or equal to it, using a fixed lower floor if there are none. Add the current credit and divide by 20. This one function of the listed reports and credit gives every target exactly. Along a book all marks are nondecreasing and the credit increases, so its dates increase strictly. The fitted table proves feasibility only.

## Reproduce the result

Run `python3 -IBS check.py` here. The replay checks the signed identities, full causal pasts, all registered traces and the bounds. With NumPy and the native compiler, `python3 -IB acquire.py` repeats all eight registrations on five preparations, two service traversals and two priorities. It checks the earlier records under each change of registration.

Sources 7, 25, 67, 69 and 131 registered separately with 186. Observer 172 is on the same registration lane as 186. We registered 172 with each payer of 186, namely 145, 149 and 233. At each payment use the payer’s last delivered mark before issue, match by ordinal and take a running maximum at 186. The opening reports come from [the earlier archive](../marks/README.md). The reconstruction agrees with the count of 172’s receipts in each causal past. Combining these separate registrations relies on matched books. Simultaneous access to all these reports, a physical clock rule and independent elapsed readings remain open. A reader that stores a specific early report or responds differently to a larger mark lies outside the window test.
