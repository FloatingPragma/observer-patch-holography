# Can receipt counts replace the buyer's clock?

**2a and 2b · Level-indexed repair v0.1.** On the [eight-reader path](README.md), reversing the drive reverses the relative rate of two receipt counters. Grouping receipts lets both readers recover the reference count over long periods. It fails on individual purchases. A different local comparison recovers individual intervals at two distances, and the books explain all misses at a third.

## What the two end readers see

At U call P outside and B inside. At D call H outside and W inside. On L, P reads U's latest date when hearing Q just after its own purchase. Q reads D's latest date when P pays it. Use the reversed comparisons on R and both pairs on X. Number purchases from one. Ignore any opening intake at the buyer before its first triple.

Set cuts by the two dates returned at purchase 500 and purchase 877 on L and R, or 875 on X. Take the intervening book after the first receipt through the second inclusive. The following counts were identical on every translation of the opening cut from 500 until the ending purchase reached 1,100.

| Position | Purchases | Outside alone | Inside alone | Both together | Issues on each door |
|---|---:|---:|---:|---:|---:|
| Near the drive | 377 | 322 | 0 | 55 | 144 |
| Far from the drive | 377 | 3 | 21 | 0 | 8 |
| Both buyers active | 375 | 300 | 0 | 75 | 150 |

The turn prediction uses $3t_i=t_{i-1}+t_{i+1}$ on complete cycles with no extra grants or change of pending work. For a single input of 377 and zero beyond the far end, the six passive turn counts are $144,55,21,8,3,1$. Between two inputs of 375 the four counts are $150,75,75,150$. The table tests the two end stations of the four. The balance alone cannot specify when the return marks will advance.

The near reader gets 432 receipts and the far reader 24. Reversal changes the ratio between the same two readers by a factor $18^2=324$. Give each reader any fixed nonnegative price per incoming and outgoing door, with a nonzero reading. Every component of the near vector exceeds the corresponding far component by a factor of at least $55/21$. Thus the ratio between the readers changes by at least $(55/21)^2$, even with separate prices.

Even signed fixed prices cannot recover a unit rate on all three drives. At a given reader add the L and R vectors per purchase. Their sum is $380/377$ times the X vector per purchase. The values one, one and one violate this equality.

## A positive counter and its limit

Pay once per uninterrupted intake, booking the price at its last receipt. Give an outside-only intake price $a$, a mixed intake $b$, and an inside-only intake $c$. The three rows require

$$
322a+55b=377,\qquad 300a+75b=375,\qquad 3a+21c=377.
$$

The unique solution is $a=b=1$ and $c=374/21$. This uses the three observed intake totals as calibration. The [reader](transfer.py) checks every translated window. On **each of 72,000 single purchase comparisons** the returned mark advances the priced counter by a value other than one. The distant reader can work regularly even as several reports arrive together or the latest report stays unchanged. These observations exclude this comparison as an exact step clock. They leave proper time open.

## A local prediction for finer dates

Start at buyer zero along a single arm. At depth $r$ consider consecutive receipts from the preceding station. Read the partner's latest date on each. Let $b$ count payments made back to that station in between. Use the same numbers as in the [work calculation](../README.md), $D_0=1$, $D_1=3$ and $D_j=3D_{j-1}-D_{j-2}$. Guess the gap as $D_{r-1}-D_{r-2}b$.

| Depth | Local guess | Gaps tested | Misses |
|---|---|---:|---:|
| 2 | $3-b$ | 15,084 | 276 |
| 4 | $21-8b$ | 2,180 | 0 |
| 6 | $144-55b$ | 286 | 0 |
| 4 with both buyers | $21-8b$ | 5,256 | 0 |

We inferred the fourth-station pattern on the first books and tested the sixth with new registrations. The second-station failures divide equally between one too high and one too low. The check stops at the last matched buyer issue through 1,100. With two buyers six initial receipts have no preceding chain from the selected buyer. They are counted separately. No ordinary receipt was discarded on the basis of its measured gap.

## Where the correction comes from

For each marked arrival match the corresponding payment at the preceding reader by ordinal. At that payment trace its latest receipt from one step nearer the buyer. Continue to the buyer. At a successful trace ending at purchase $k$ the delivered partner date is $k-1$. Indeed the partner has heard $k-1$ payments when it pays the buyer before purchase $k$, once the exchange is underway. No other path bypasses a reader and no return can carry a newer partner report from farther down the chain. The reader checks this offset directly.

At intermediate station $i$, record the unspent excess just after the selected issue. Add the number of payments back from $i+1$ up to its selected issue that $i$ has yet to receive at its own cut. At the final station cut immediately before the marked receipt. Call the sum $E_i$. Between two traces write $q_i$ for the increase in the selected forward issue ordinal, $q_0$ for the buyer gap, $q_{r-1}=1$ and $q_r=b$.

Successive issues through the same door are three payments apart. Exactly $q_i$ payments go through each door between the cuts. Incoming payments from behind number $q_{i-1}$. Incoming returns number $q_{i+1}$ less the change in the outstanding returns. Balancing the books gives

$$
3q_i=q_{i-1}+q_{i+1}-\Delta E_i,\quad
q_0=D_{r-1}-D_{r-2}b+\sum_{i=1}^{r-1}D_{i-1}\Delta E_i.
$$

Substitution from $i=r-1$ down to one gives the second equality. All 22,806 assigned gaps balance, including the 276 misses. This calculation uses the intermediate books retrospectively. The observable at the last reader alone gives the shorter guess. The identity does not require the correction to vanish on other drives, paths or initial hands.
