# Eleven observers can exhibit the four longest payment paths

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observers 131 and 170 can each count a longest chain of payments between two receipts. Each does it twice. On **3,018 matched trials** they agree on both counts. Exactly two sets of eleven observers can exhibit all four chains across these trials. No smaller fixed set suffices. Four entries at 170 predict which pair of counts they will find.

[Original comparison](README.md) · [Local counter](WINDOW.md) · [Other observers’ receipts](OUTSIDE.md) · [Proof replay](panel.py) · [New trials](challenge.py) · [Native acquisition](ten.py)

## The observer comparison

On openings A, B and C use the [purchase at 18’s lifetime receipt 57](../PULSES.md#three-payments-before-the-return). At 170 number the receipts from 135 as B pulses. At 131 number those from 170 as A pulses. Compare the two intervals between $B_2,B_3,B_8$ with those between $A_1,A_2,A_6$. Each pulse must end its consecutive run of receipts. Each selected B pulse must lead to the corresponding payment to 131 within the next three issues, before another receipt. Match the directed payment ordinal exactly. A trial with fewer matches still has signed records, but lacks the specified comparison.

Follow [signed issues to matching receipts](README.md#what-the-path-length-measures) and move forward within a book. Count one per transfer, zero for a step within a book. Start the maximum anew at the first receipt of each interval. Both readers find the same maxima. In each case the two maxima add to the separately checked maximum over the whole span.

| First interval | Second interval | Earlier 2,904 | Ten buyers | Eleven buyers | Ratio |
|---:|---:|---:|---:|---:|---:|
| 6 | 24 | 192 | 27 | 27 | 4 |
| 6 | 26 | 2,712 | 9 | 9 | 13/3 |
| 4 | 26 | 0 | 21 | 21 | 13/2 |

The ratios in this table are ratios of counts. The [timing implication](#what-the-timing-assumption-buys) has an extra hypothesis.

## What the new grants changed

Transfer one unit from 46 to 14. Add one each at 0, 5, 12, 14, 25, 29, 31 and three of 27, 44, 50, 71. This is the [ten-buyer test](ten.json.gz). In the [eleven-buyer test](eleven.json.gz) add one further unit at 46. Each menu gives twelve purchases over the three openings. For each purchase try ten separate choices of additional grants.

| Additional unit at each of | Trials per menu | All three matches | Counts when matched |
|---|---:|---:|---|
| None | 12 | 12 | 6 then 24 or 26 |
| 77, or 106 separately | 24 | 24 | 6 then 24 |
| 96 | 12 | 12 | 4 then 26 |
| 168 | 12 | 9 | 4 then 26, exactly when 71 is among the buyers |
| 135, or 215 separately | 24 | 0 | |
| Both 77 and 106, both 96 and 168, or both 135 and 215 | 36 | 0 | |

**First forecast.** We expected the earlier pair of path counts and the [fifteen-entry bill](WINDOW.md) to transfer across the ten-buyer test. The three payments still matched in only 57 of 120 trials. Even if we keep the bare pulse ordinals in all 120, the two full path triples agreed in 62. The local bill gave both counts at 170 in 36. The [original four positions](README.md) gave its second count in 90. The [signed score](OUTSIDE.md) gave 9 then three halves of that second count at both observers in 36.

Among the 57 matched trials the bill and the score passed the first 36 ordinary and single 77 or 106 cases. Both failed on all 21 extra grants at 96 or 168 that kept the matches. At 96 the bill gave 5 then 25 or 26, and the score advanced by 14 then 31 or 34. At 168 the bill gave 6 then 24 and the score advanced by zero then 31 or 34. The four positions missed the second count on six trials with a unit at 96, exactly those with both 50 and 71.

**Revised forecast.** We selected the matching conditions in the table and the two local rules below after the ten-buyer results. We fixed them before acquiring the eleven-buyer records. The matching decision passed all 120 and both predictions passed all 57 matched trials. In all 57 the wider signed records changed, but both local signed prefixes and their mutual credit reports through the last pulses were identical to their ten-buyer counterparts. This tests transfer under a change elsewhere. There were no new local inputs on the matched trials.

## How 170 predicts the counts

Use `A,B,C` for receipts from 131, 135, 215 respectively and `a,b,c` for issues to the same neighbours. Number every signed entry after the purchase from one. On the matched menu read **17, 20, 27 and 31** in order. Entry 31 precedes the last pulse.

| Four letters | Predicted first and second counts |
|---|---|
| `BBBA`, `BBcA`, `bBBA`, `bcBA` | 4, 26 |
| `AccB`, `bccA`, `bccB` | 6, 24 |
| All others on these trials | 6, 26 |

The [disjoint pairs](MEMORY.md#four-fixed-entries-suffice-and-are-necessary) on the earlier trials still require four fixed positions through 31. The prediction assumes the specified comparison is available. It does not certify the matches from the four letters.

An alternative instrument adds a positive amount at every entry. Retain the [original charges](WINDOW.md#a-positive-rule) except for these replacements. Look at the last fifteen letters including the current one, or the entire book since the purchase if shorter. Match the entire string.

| Letters | Amount |
|---|---:|
| `AcBbABa`, `AcBbABac`, `AcBbABacCbA`, `AcBbABacCbAB` | 1/2 |
| `AcBbABacCbABa` | 3 |
| `aAcAbBaABcbCaAc`, `aAcABbaAcBCbaAc` | 2 |

This recovers both counts on all 3,018. The [four earlier purchases](WINDOW.md#why-a-shorter-window-fails) still exclude a shorter window even with running totals. Four isolated entries and fifteen consecutive entries answer different questions. The latter instrument has to advance on every operation.

## Which books exhibit the paths?

Take **71, 96, 100, 131, 135, 143, 168, 170, 174 and 215**, plus either **69 or 213**. Keep the entire local order in each chosen book. Only use payment steps with both ends in the set. The [replay](panel.py) finds the same four maxima in either set as in the full records. The upper bound comes from the full records. The eleven books exhibit paths attaining it. The minimum concerns exhibiting these paths, not learning the answer, which 170 can do from four entries on the stated domain.

Just four ten-buyer trials on opening A force the two choices. Use 106 with 27-44-71 and 27-50-71, 168 with 27-44-71 and 96 with 27-44-50. The triples specify the last three of the ten buyers.

To see why the search is exhaustive, keep the best count at each reachable entry and the inclusion-minimal sets of observers attaining it. At a receipt compare the previous local count with one plus the matching issue’s count. Keep the better family and merge the families on a tie. Add the receiving observer when taking a payment. Any continuation from this entry is available to every maximizing prefix. A smaller set can therefore replace a larger one containing it. A worse count cannot catch up along the same continuation. Induction gives exactly the needed minimal sets at each stop.

For the next interval take unions of a set already sufficient and a set realizing the new maximum. Again discard supersets. Throughout, discard sets larger than eleven while keeping the unrestricted best count, since later unions cannot shrink them. The [four-trial computation](challenge.py) leaves precisely the two sets above. A different set per purchase or a different task could have a lower minimum.

## What the timing assumption buys

Use the eleven books with 69. Suppose that within each purchase observer units have positive affine conversions and each directed contact takes a positive, repeatable duration from the sending intake close to the receiving intake close. Use every matched payment within the set launched during the first three issues after a close, before the next receipt. Handling is included. Opposite directions can differ. Different purchases can have different durations.

Let $U$ be the sum of the two directed durations between 131 and 170. For a table row with counts $m,n$, **both readers must measure gaps of $mU/2$ and $nU/2$ in comparable units**. In particular a grant at 96 predicts gaps of $2U$ and $13U$, while a grant at 77 predicts $3U$ and $12U$.

The proof uses the [earlier elimination](../PULSES.md#a-common-ratio-from-a-wider-set-of-records) on the eleven books alone. Write each close date as a component origin plus the signed sum of directed delays along a spanning tree. Every remaining edge gives a homogeneous equation in the delays. In [integer elimination](panel.py) each gap’s path sum minus its claimed multiple of $U$ reduces to zero against those equations. Each pair of stops lies in one component. Neither origins nor a common rate across purchases enter the conclusion. The minimum of eleven above is for exhibiting the chains. The timing proof only establishes sufficiency.

**Existence check.** The [earlier assignments](README.md#which-timing-statement-survives) restrict to these contacts. For the new trials take the maximum number of handoffs reaching each close from the purchase boundary as trial dates. On the matched 168 loads these dates give 10 at 174’s credit 14 and 12 at 135’s credit 27. Change the first trial date to 11. With this exception the dates are unchanged. The [check](challenge.py) verifies a unit gap on every selected arrow. It propagates the latest assigned date through all signed dependencies, including those outside the eleven, and checks strict increase at each next dated close. In a finite order all undated entries can then be inserted between their predecessors and successors. Changing an assigned date leaves the observer’s original entry intact.

## Two calendars on exactly the same books

Take 27, 50, 71 with an extra unit at 168. This gives six matched trials over the three openings and both menus. We selected this comparison after the trials. Apply the [four-reader clock](../../../../radar/DISPATCH.md#how-the-dates-were-chosen-and-tested). At each pulse let $X$ list the lengths of the signed prefixes reached at 77, 106, 50 and 71 in that order. Count issues too. Reconstruct the lengths when the observers compare books.

| Payment | $X$ at the B pulse | $X$ at the A pulse |
|---|---|---|
| $B_2$ to $A_1$ | 18, 4, 24, 28 | 18, 4, 24, 28 |
| $B_3$ to $A_2$ | 25, 11, 35, 37 | 25, 11, 35, 37 |
| $B_8$ to $A_6$ | 68, 42, 88, 90 | 68, 42, 88, 90 |

Consider dates $a+(i-1)P+f(X)$ at $A_i$ and $b+jQ+f(X)$ at $B_j$. Allow any common function and fresh origins and positive increments on each purchase. Within each row the two contributions from $f$ cancel. Calling the differences $D_1,D_2,D_6$ in table order gives

$$
D_2-D_1=P-Q,\qquad D_6-D_2=4P-5Q,\qquad 5D_2-4D_1-D_6=Q.
$$

The three delays span **at least $Q/5$** because the last sum is at most five times their range. Here $Q$ is the residual B increment after the common contribution. This excludes repeatable delays even if the four lengths receive nonlinear prices.

**A test on the observers’ own clocks.** Write $a_1,a_2$ for the two elapsed gaps at 131 and $b_1,b_2$ for those at 170 in comparable units. The same cancellation gives

$$
(a_2-4a_1)-(b_2-4b_1)=-Q<0.
$$

In particular $a_2/a_1\ge4$ together with $b_2/b_1\le4$ is impossible in this family. Each inequality can be tested locally without knowing the conversion.

| Reader | Lifetime receipts | Gaps | Signed entries after purchase | Gaps |
|---|---|---|---|---|
| 131 | 29, 31, 46 | 2, 15 | 10, 15, 45 | 5, 30 |
| 170 | 20, 23, 35 | 3, 12 | 6, 12, 36 | 6, 24 |

Thus every fixed nonnegative mixture of these two local counts with a positive first gap gives a ratio **between 6 and 7.5 at 131 and exactly 4 at 170**. Even different mixtures at the two readers fail the displayed test. They also fail the equality of ratios required by the three repeated delays. These are directly recorded local clocks. Giving their ticks a constant physical duration would conflict with either proposed explanation.

**Sharpness on the full pulse order.** Let $f(X)=12(X_1+X_2)+30(X_3+X_4)$, $a-b=105$ and $Q=40$. The [replay](challenge.py) checks every ordered comparison on both pulse trains, including paths through other books. With $P=48$ the three delays are 25, 33, 25. Their range is 8. With the earlier choice $P=46$ the delays are 25, 31, 15. Both calendars respect the orders.

The second choice predicts intervals 814 then 4252 at 131 and 808 then 4268 at 170. The [eleven-reader hypothesis](#what-the-timing-assumption-buys) gives ratio $13/2$ at each observer instead. Even without a shared unit, timing the two gaps at just 170 would test $4268/808$ against $13/2$. This compares two specific rules for assigning durations to the same records. It does not establish either as physical time.

**Does the later payer matter?** [A separate handling test](WAITING.md) allows different delays for different issue positions and subsequent payers. On five of these six trials, payments with at most one later payer already force the ratio. The sixth leaves a single weighted comparison. Using only final receipts permits an explicit change of ratio on all six.

## How to distinguish durations

The three selected payments alone do not force a ratio. In the unit assignment the six closes occur in alternating order $B_2,A_1,B_3,A_2,B_8,A_6$. For any $R>0$ choose $0<d<\min(1,R)$. Assign the B dates $0,1,1+R$ and the corresponding A dates $d,1+d,1+R+d$. Increasing interpolation between the six dates, extended with positive slopes outside them, preserves the entire order. It also preserves equal delays on the three selected comparisons. Other directed delays can change. This gives arbitrary common ratios with the same ordered observations and leaves the need for an independent clock test explicit.

For example, a phase counter at 170 with independently established constant rate and recorded whole turns could read $\phi_2,\phi_3,\phi_8$. Put $x=\phi_3-\phi_2$ and $y=\phi_8-\phi_3$. At ratios 4 and 13/3, $6y-25x$ equals $-x$ and $+x$ respectively. If the error of each phase reading is at most $\epsilon$, the error of this test is at most $62\epsilon$. A true first gap greater than $62\epsilon$ suffices to distinguish the signs. With the grant at 96 compare $y/x=13/2$ against 5 from regular B pulses. No such independent phase calibration is used here. Neither pure flight times nor curvature follow from the path calculation.

### What can be learned before and after the last pulse?

[The first determination](WHEN.md) comes after the last pulse under the short-wait equations. [A clock at 215](NEIGHBOUR.md) would test the two calendars using intermediate pulses if its ticks were independently regular. [The next payee at 170](HAND.md) puts a lower bound on memory for an autonomous clock reproducing these readings under the timing assumptions.

[Two further menus](REPORTS.md) isolate the one peer whose reports distinguish the assigned intervals on 296 matched purchases. [The next payments to 96](BRIDGE.md) compare three clocks. [One additional grant at 75](THIRD.md) changes what the short waits force.

## Reproduction

Run `python3 -IBS window.py`, `python3 -IBS outside.py`, `python3 -IBS panel.py` and `python3 -IBS challenge.py` here in addition to the [original checks](README.md#reproduction). Use `python3 -IB ten.py` with NumPy and the reference build tools to reproduce the archives in both traversal orders. The optional `--record` only creates missing archives.
