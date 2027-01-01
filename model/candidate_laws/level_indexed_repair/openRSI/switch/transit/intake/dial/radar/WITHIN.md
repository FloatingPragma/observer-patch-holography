# Two flights in a single run

**2a and 2b · bounded Level 202 · seed 1477 · q97.** With the four outside readers fixed, in 12 of 18 fresh trials the same purchase supplies the rate comparison and the later flight test. The observers may choose different clock rates on every trial. In the other six, the same twelve credit readings permit either flight ordering even at fixed pulse dates.

[Exact limits with all 317 other journals](BOUNDS.md) · [Testing a third observer’s dates](BALANCE.md)

[Clock family and earlier controls](DISPATCH.md) · [Signed records and direct marks](within.json.gz) · [Replay](within.py)

## What 131 and 170 read

Use opening B after 18’s credit 57 and the ordinary priorities. On top of the standard purchase with one unit moved from 46 to 14, give every buyer seven more units and two chosen buyers one additional unit each. Select two from 0, 5, 12, 14, 25, 27 and 46. Exclude the earlier pairs 0–5, 12–14 and 25–27. We selected these stops on those three earlier pairs and three single grants.

As before $A_i$ is the $i$th receipt at 131 from 170, $D_i$ the corresponding issue at 170 and $B_j$ the $j$th receipt at 170 from 135. Each observer counts after the cut. The following forecast held on **all 18** new pairs under both service traversals.

| Receipt at 131 | Own credit | Latest from 170 | Receipt at 170 | Own credit | Latest from 131 |
|---|---:|---:|---|---:|---:|
| $A_{10}$ | 60 | 46 | $B_{13}$ | 48 | 60 |
| $A_{17}$ | 85 | 68 | $B_{21}$ | 68 | 84 |
| $A_{28}$ | 121 | 100 | $B_{33}$ | 101 | 120 |

The first row orders $A_{10}$ before $B_{13}$. In the second row 170 issued payment 17 after $B_{21}$. In the last row it issued payment 28 before $B_{33}$. Matching signed entries confirms both dispatches. Thus the flight comparison excludes the sender's wait.

## One assumption removed

Let $X$ be the lengths of the signed histories of 77, 106, 50 and 71 in the causal past of each pulse. Compute them when the observers compare books. The two $X$ values within each of the first two rows agree on every trial. They also agree in the last row on exactly the 12 pairs without buyer 46.

Give each pulse a local contribution with increments $P$ at 131 and $Q$ at 170, an arbitrary origin at each reader and a common contribution $f(X)$. All these choices can change between purchases. Within a matched row, the contribution $f(X)$ cancels.

* On the 12 trials, $A_{10}\prec B_{13}$ and $B_{21}\prec A_{17}$ require $7P>8Q$.
* The dispatch interval lies strictly inside the interval from $B_{21}$ to $B_{33}$. The change in flight time therefore obeys
$$
F_{28}-F_{17} > 11P-12Q > 4Q/7.
$$

Even constant local increments can be relaxed. After subtracting the common contributions, let $P_1,Q_1$ be the positive mean increments between the first two rows and $P_2,Q_2$ those between the last two. The sign follows whenever $P_2/Q_2\ge(21/22)P_1/Q_1$. Indeed the first ratio exceeds $8/7$, so the second exceeds $12/11$. What remains to test physically is that common contribution and the stability of the residual local rates **within** a trial.

## A test that needs no common unit

There is another matched pair on all twelve trials. $B_3\prec A_2$ with the same four prefix lengths, $(30,11,40,44)$. Together with $A_{10}\prec B_{13}$ it requires $8P<10Q$. This gives a test of the constant-increment family using only ratios on each observer’s own clock.

Call the two elapsed intervals between successive rows $a_1,a_2$ at 131 and $b_1,b_2$ at 170. Write $R_A=a_2/a_1$ and $R_B=b_2/b_1$. In comparable units the matched contributions cancel, giving

$$
a_1-b_1=7P-8Q>0,\qquad
3(a_2-b_2)-7(a_1-b_1)=4(5Q-4P)>0.
$$

So $R_A$ is a weighted mean of $R_B$ and a number strictly above $7/3$. In particular **$R_A>\min(R_B,7/3)$**. Neither reader needs the other's conversion to test that inequality.

| Candidate duration at the three stops | Intervals at 131 | Intervals at 170 | Ratio at 131 | Ratio at 170 |
|---|---|---|---|---|
| Own receipt ticks | 25, 36 | 20, 33 | 1.44 | 1.65 |
| [Longest payment path](../returns/peer/relay/contact/README.md#what-the-path-length-measures) between stops | 42, 74 | 40, 78 | 37/21 | 39/20 |

**Both readings fail the inequality on all twelve trials.** The first counts each observer’s native receipts. The second is reconstructed from matched payments, restarting the count at each interval. No constant rescaling of either reading supplies the elapsed intervals of this family. An independent clock could test which account describes its measurements. The duration interpretation of the flight bound remains conditional.

## A control with one different issue

Compare 0–12 and 0–46. The table agrees, and four further marks at the last row also agree. In separate native registrations 131 receives credits 227 from 50 and 120 from 106. Observer 170 receives 179 from 77 and 216 from 71. Yet the later comparison of the signed histories finds a difference.

| Extra buyers | $X$ at $A_{28}$ | $X$ at $B_{33}$ |
|---|---|---|
| 0 and 12 | 270, 190, 334, 336 | 270, 190, 334, 336 |
| 0 and 46 | 270, 190, 334, 335 | 270, 190, 334, 336 |

Entry 336 at 71 is an issue to 100. It advances the signed history without advancing 71’s receipt clock.

Keep the [four-reader formula](DISPATCH.md#how-the-dates-were-chosen-and-tested), varying only the coefficient $c$ on 71’s signed entries. The earlier 3,257 settings and these 18 admit **exactly $c>21$**. On opening A with seven extra each and one more at 44 and 71, the ordered gap from $A_{20}$ to $B_{24}$ is $c-21$. The replay checks weak order at 21 and strict order at 22 throughout. Every gap is affine and nondecreasing in $c$ because reached histories are nested on ordered events.

On 0–46, the change in flight exceeds $26-c$. At $c=30$ the sign is free. On **all six** trials with 46, the replay holds every pulse date fixed and places issue 17 half a unit before arrival. Issue 28 can lie a quarter, a half or three quarters of a unit before arrival. The replay checks every predecessor relation through the full signed books. The three choices give shorter, equal and longer flights.

## Four stops rule out mixed counters

Could each observer build a clock by giving different weights to receipts, issues and longest payment paths? **All 18 trials exclude every fixed nonnegative combination** as a way to realize the constant pulse increments and shared contribution above. The weights may differ between observers and change on every trial.

We selected these stops after examining the books. Pair $(A_{17},B_{21})$, $(A_{29},B_{34})$, $(A_{31},B_{36})$ and $(A_{32},B_{37})$. Within each pair, the causal past reaches exactly the same signed prefix at **every other observer**. The replay follows matching issues backwards to check this. Any common function of those prefixes cancels, even one that counts delays at every other observer separately. Equal prefixes do not mean simultaneous stops.

Let $\Delta$ be elapsed time at 131 minus elapsed time at 170 over each of the three intervals, expressed in comparable units. Each row gives three successive increments.

| What advances | 131 | 170 |
|---|---|---|
| Selected pulses | 12, 2, 1 | 13, 2, 1 |
| All receipts | 39, 6, 3 | 35, 6, 3 |
| All issues | 39, 6, 3 | 36, 6, 3 |
| Longest payment paths | $L_1,L_2,L_3$ | $L_1,L_2,L_3$ |

The paths vary across purchases, with $L_2\ne 2L_3$ in every case. The first row requires

$$
\Delta_2=2\Delta_3,\qquad 12\Delta_3-\Delta_1=Q>0.
$$

The first equality forces both path weights to be equal, since the receipt and issue counts already obey it. The paths now cancel from every difference. Call the receipt and issue weights at 131 $r,s$ and those at 170 $u,v$. The second comparison gives

$$
12\Delta_3-\Delta_1=-3(r+s)-u\le 0.
$$

This sign conflict holds with free unit conversions. An independent clock reading could test both comparisons without reconstructing the common function. The exclusion concerns this family of elapsed times. It leaves the observed order, the native receipt clocks and the possibility of varying pulse increments intact.

### Finding the stops without a shared starting mark

On completed books 131 counts backwards from its last receipt from 170 by **15, 3, 1, 0** such receipts. Observer 170 counts backwards from its last receipt from 135 by **16, 3, 1, 0**. These are the same four pairs in all 18 trials. Move only the penultimate stop at 170 one pulse earlier and between 114 and 196 other books disagree on the reached prefix.

The comparison survives prepending any earlier history that joins through the local book starts and preserves the payment matches. Every receipt in this segment has its issue in the segment. Both first stops already reach entries on both readers’ books, since $A_1\prec B_3\prec B_{21}\prec A_{17}$. At each pair, the other 317 reached prefixes agree. Thus both sides reach the same set of book starts and inherit exactly the same earlier ancestors. No path between two retained stops can go back through those starts. Reindexing pulses changes only their origins.

This removes the need for either reader to recognize 18’s credit 57 when locating these stops. The preparation and the choice of payers remain supplied. This is a retrospective test on completed books. It gives no advance notice that a particular receipt will be the last.

## Does one more issue explain the conflict?

Use [opening A with seven extra each and another unit at 44 and 71](paired.json.gz). At $A_{20},B_{24}$ the four lengths agree except for entry 269 at 71, an issue to 100 reached only at $B_{24}$. Let $C$ be the resulting increase in the common contribution. The two preceding pairs $(A_{14},B_{17})$ and $(A_{17},B_{21})$ match. For these three pairs, $\Delta_2-\Delta_1=Q-C$. Receipts advance by 11 then 11 at 131 and 10 then 10 at 170. Issues advance by 11 then 10 and 10 then 10. Paths advance by 18 then 16 and 18 then 18. A nonnegative mixture would therefore require $C\ge Q$.

**That local bound cannot calibrate the issue.** Leave the disputed pair out. Take $(A_{13},B_{16})$, $(A_{14},B_{17})$, $(A_{17},B_{21})$ and $(A_{22},B_{26})$. Apply $-7\Delta_1-2\Delta_2+3\Delta_3$. The pulse counts give $2P>0$. Applying the same coefficients to receipts, issues and paths gives $(-2,-2,0)$ at 131 and $(5,8,0)$ at 170. Their weighted difference cannot be positive.

This last test also holds for a common contribution nondecreasing under extension of all other signed histories. The first three pairs match all those histories. At the fourth, $B_{26}\prec A_{22}$ and 43 other histories extend. The pulse result only increases by three times the extra contribution. No choice of price for entry 269 resolves the contradiction.

Run `python3 -IBS within.py` in this directory. To repeat five paired registrations and both service traversals use `python3 -IB within.py --acquire`. The 18 trials all admit the previously chosen pulse formula. The experiment has no independent calibration in seconds or matched gravitational source.
