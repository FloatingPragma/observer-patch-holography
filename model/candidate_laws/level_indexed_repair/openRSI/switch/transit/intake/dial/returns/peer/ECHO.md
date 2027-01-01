# A return that takes twice or three times as long

**2a and 2b · q97 · Level 202 · seed 1477.** At 131, an earlier report from 170 distinguishes two [purchases](MENU.md) before the next exchange starts. In both, 131 pays 170 at credit 57 and hears back at credit 58. The mark from 170 goes from 43 to 46 in both. On C/12-50 the second return should take **three** times the first. On C/14-50 it should take **twice** the first. These are duration predictions under repeatable directed delays between intake closes. The credit marks and signed payments are measured.

[Native pair](meet.json.gz) · [Two-reader checks](early.py) · [All 198 duration proofs](stress.py) · [Clock assumptions](README.md#the-clock-question)

## How to find the same exchanges on two clocks

Match the payment ordinal on the directed contact. The launch is the intake close funding the first service and the arrival is the close containing the payment. Use the [resident convention](../../../README.md#which-comparisons-are-available). In all 198 books we find

| Leg | Launch | Arrival |
|---|---|---|
| First outward | 131[54] | 170[$p$], with $p=42$ or 43 |
| First reply | 170[43] | 131[$h$], with $h=55$ or 56 |
| Second outward | 131[57] | 170[$q$], with $q=44,45$ or 46 |
| Second reply | 170[46] | 131[$k$], with $k=58$ or 59 |

After identifying the paths we predicted the four marks at the closes, then registered 170 and 131 directly. On all 198 the live mark of 170 at 131 jumps from 40 to 43 at $h$ and from 43 to 46 at $k$. Conversely 170 sees 54 and 57 at $p$ and $q$. Simply stopping when 170 **first** sees those marks would be premature. Both appear one receipt early on 130 books, the first alone on 51 and the second alone on 17. An intake can still be taking payments. The reports let 131 find both stops on this menu. At 170 also check the boundary of the intake. No timestamp from a common clock enters the matching.

## Two observers can test the ratio

The earlier round 170[19] → 131[28] → 170[20] measures a reference $b=[19,20]_{170}$. Record the local waits $U=[p,43]_{170}$ and $V=[q,46]_{170}$, taking a coincident pair as zero. At 131 measure $E=[54,h]_{131}$ and $T=[57,k]_{131}$. If the sum of the two cross-contact delays is the same on these three rounds after constant unit conversion, then

$$
\frac{T}{E}=\frac{b+V}{b+U}.
$$

Indeed each elapsed time at 131 is the common cross-contact sum plus the corresponding wait at 170, converted to 131’s units. Both sides are measured locally and the conversion cancels. The sum condition is weaker than repeating each directed delay. A delay includes handling. A flight time cannot be inferred without another comparison.

For a stronger check, use the first two outgoing payments 131[24] → 170[18] and 131[28] → 170[20]. Freeze $c=[24,28]_{131}/[18,20]_{170}$. If the directed delays repeat separately, then subtracting the dates of matching arrivals eliminates the respective delays. Reserve the three checks

$$
[28,42]_{131}=c[20,33]_{170},\qquad
[54,57]_{131}=c[p,q]_{170},\qquad
[h,k]_{131}=c[43,46]_{170}.
$$

The first uses 131[42] → 170[33] in the payment past of 131[54]. Also check $E=c(b+U)$ and $T=c(b+V)$. This separates the two directions even when changes in their delays cancel in the ratio. The calibration uses no late interval. These are comparisons of records, with no assumption that 131 receives 170’s clock readings before its own reply.

**Resolution.** In common units let each later sum differ from the early sum by at most $\epsilon b$ with $\epsilon<1$. Then $|T/E-(b+V)/(b+U)|\le \epsilon(1+(b+V)/(b+U))/(1-\epsilon)$ by bounding the numerator error and the lower denominator. Add the propagated clock uncertainty. For predictions 2 and 3 the bands stay disjoint if $7\epsilon/(1-\epsilon)+2\delta<1$, where $\delta$ bounds the additional error per comparison. This tolerance concerns the two-reader comparison given the wait readings. The wider network elimination below uses exact delays.

## Which predictions transferred?

On the [five earlier books](six/README.md) the payer order at 170[44,45] predicted an immediate return for 135 then 131, or a particular detour through 215 for 131 then 135. On the 198 books the first order gives the specified direct path on 7 of 27 and the second gives the specified detour on 110 of 171. Only 68 books retain the full earlier proof including its first return and six calibration paths. On C/0-27, for example, 170 pays 215 between receipts 44 and 45. The earlier prediction misses a service. The second return ends at 59 on A/27-44 and C/27-44.

Allow all repeated directed delays within each purchase on the 162 residents. [Exact elimination](stress.py) on the actual matched legs forces these outcomes in units of each book’s own $R=r_{0,5}$. The [local handoff count](../chain/README.md) provides a strict assignment and passes the earlier and later checks.

| $E/R$ | $T/R$ | $T/E$ | Books |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 7 |
| 1 | 2 | 2 | 117 |
| 1 | 3 | 3 | 37 |
| 2 | 2 | 1 | 13 |
| 2 | 3 | 3/2 | 24 |

Raw receipt counts pass the ratio on just two books. The conversion from the early pair is 2, whereas the next launch pair gives $14/13$. Both later directed checks fail on every book.

We also reconstructed every choice of one opposite-lane source per reader. Use that source’s latest delivered credit as the date, requiring the tested calibration and directed intervals to be positive. The best fixed pair for the two later directed checks is 170 at 131 and 135 at 170, passing 167 books. Adding the earlier check at 42 and 33 lowers the best total to 87 with sources 14 and 31. Requiring both return lengths with a positive reference round as well leaves only 170 and 65, passing 34. These counts allow the conversion to be recalibrated on each book and impose no additional tests between stops. They are upper bounds for a full clock of this kind. We reconstructed the alternatives from matched pasts, rotating neither source during a purchase.

## What the later exchange forgets

For C/12-50 and C/14-50 the following facts hold simultaneously.

* At 131 the reference $[24,28]$ equals $4R$. The later $[57,58]$ equals $3R$ and $2R$ respectively. The signed local entries in both windows agree. Even the list of **every source whose mark advances**, with its old and new numbers at each receipt in each window, agrees exactly. On the later exchange 23 sources advance.
* At 170 the early $[19,20]$ equals $R$ and $[45,46]$ equals $2R$ and $R$ respectively. The lists of changes again agree, with 30 and 17 advances. At this reader the local payment order differs.
* Before the second round, 131 already saw 40 versus 43 from 170 at receipt 55. At 170 the mark of 131 at 44 was 57 versus 54. Either distinction separates this pair. Other purchases can share these values.

Thus even a nonlinear rule using all changes within the two windows and the signed entries there at 131 cannot reproduce $[57,58]/[24,28]$ on both. A clock may use previous readings or the absolute levels of unchanged marks. This excludes explanations that use only what advanced in the two windows.

A related test uses $T/E$ alone. Let $A_i$ and $B_i$ be the vectors of changes across the two returns at 131, including 131’s own credit. Use the six C purchases with extra buyers in order 0-29, 0-5, 12-50, 25-29, 25-50, 5-12. All have $h=56,k=58$. Put $F_i=B_i-(T/E)_i A_i$. The measured vectors satisfy

$$
F_1-F_2-F_3-F_4+F_5+F_6=A_3.
$$

Any fixed weighted sum of the live marks that gives the required ratios must annihilate every $F_i$. It would then give zero for the first return on the third purchase. This excludes even signed weights with arbitrary clock origins and positive rescaling on each trial.

Run `python3 -IBS early.py` and `python3 -IBS stress.py` here. To repeat the native pair with NumPy and the reference build tools run `python3 -IB meet.py`. The optional `--record` only creates a missing archive. An independent duration reading with bounded drift is still needed to decide whether the physical clocks follow these predictions.
