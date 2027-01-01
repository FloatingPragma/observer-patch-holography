# When 131 can build the proposed intervals from payment counts

**2a and 2b · bounded Level 202, q97, seed 1477.** On twelve purchases, give 131 a fixed nonnegative price for each type of local payment and each new credit learned about any possible partner of its monitor. **No such timer gives all 24 proposed durations on one scale.** For the twelve interval ratios alone the answer changes at exactly $P/C=23/11$. The proposed $46/26$ falls below that threshold.

[Orders and calibration](SPLIT.md) · [Reconstruction and integer checks](gains.py) · [Sixty direct registrations](gains.json.gz)

## What the timer may use

Use the [twelve further purchases](FURTHER.md#further-purchases-with-two-units-at-135) without intervening probes. Start from B at 18's credit 57. At observer 131 use its 27th, 28th and 29th post-cut receipts from 170. Count after the starting receipt through the ending one. The stops on 131's clock are 117, 121, 124, except that the first is 118 at buyers 44 and 46 and 116 at 50. Always identify the pulse first.

The timer gets one count for each direction on each of 131's three doors and the change in the latest known lifetime credit for each even partner. The replay follows local order and matched payments back through the opening. As in [the registration test](ARRIVAL.md), compare different partners on matched copies. The exclusion grants even their simultaneous use. Of 115 even partners reaching the final stops across these purchases, some have no gain during either interval. All other partners give zeros. Of 121 columns including the six local counts, 114 are nonzero. One column counts the pulse itself and contributes one in every interval.

Let $X_u,Y_u$ be the two readings of the same weighted timer at buyer $u$. The tested dates give $P+C n$ per interval, with $P,C>0$. Here $n$ counts the new signed entries reached at 135.

| Buyer | First $n$ | Second $n$ |
|---|---:|---:|
| 31 | 8 | 4 |
| 50 | 8 | 10 |
| Other ten | 6 | 6 |

As an initial control, the mark of 16 increases by 3 and 3 at buyer 27, and 4 and 2 at 31. It reproduces half of each target gain on those two purchases, which were used to select it. It passes only 14 and 25 among the other ten. Both service traversals confirm the marks.

## One scale for the durations

Take a weighted sum of the 24 readings using the following signed coefficients. Omitted buyers have coefficient zero.

| Buyer | 5 | 25 | 29 | 31 | 44 | 50 | 71 |
|---|---:|---:|---:|---:|---:|---:|---:|
| First | −43 | 0 | 0 | 0 | 8 | −12 | 47 |
| Second | −6 | 12 | −33 | −32 | 0 | 33 | 26 |

The replay checks that this sum is nonpositive on each of the 121 columns. It stays nonpositive on every nonnegative combination. The coefficients sum to zero and their dot product with the proposed gains is 172. Thus the proposed durations give **$172C>0$**. After any common unit conversion to the proposed units, at least one absolute interval error is at least $172C/252=43C/63$ since 252 is the sum of absolute coefficients.

## Each purchase with its own unit

Put $q=P/C$. Suppose only the ratios are required, with both intervals positive on every purchase. Define
$$
 D(q)=(37q+416)X_{31}-81(q+8)Y_{31}
       -60[(q+10)X_{50}-(q+8)Y_{50}].
$$
For $q=0$ and $q=23/11$ the following expressions are nonpositive on **each column**. Multiply $D(q)$ by the indicated factor, then add the listed coefficients times $X_u-Y_u$.

| $q$ | Factor | 0 | 5 | 29 | 44 | 71 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 3 | −716 | −2844 | 2216 | 936 | −96 |
| 23/11 | 11 | −3139 | −12981 | 9904 | 4329 | −444 |

The last five terms vanish on any timer meeting the five equality tests. Linearity in $q$ then gives $D(q)\le0$ throughout that range. But the targets require $X_{50}/Y_{50}=(q+8)/(q+10)$ and $X_{31}/Y_{31}=(q+8)/(q+4)$. Substitution gives
$$
 D(q)=\frac{(q+8)Y_{31}}{q+4}(92-44q).
$$
This excludes every $q<23/11$.

## A timer at the boundary

For each interval add 20 times the gain of 102, twice the gain of 250, eleven times the gain of 268 and three times the gain of 272. These weights were selected on reconstructed histories. The direct registrations confirm the following readings under both traversals.

| Buyer | Timer readings | Targets for $P=23,C=11$ |
|---|---|---|
| 31 | 111, 67 | 111, 67 |
| 50 | 111, 133 | 111, 133 |
| 71 | 63, 63 | 89, 89 |
| Other nine | 89, 89 | 89, 89 |

For $q>23/11$ add $11q-23$ per pulse to the timer. On every purchase except 71 both readings become $11(q+n)$. At 71 they stay equal and positive. Thus **all twelve ratios** are possible exactly for $q\ge23/11$.

Combining with [the pulse orders](SPLIT.md#a-sharp-bound-with-neither-rate-supplied) leaves $8/19<C/P\le11/23$ when the common local rates may be selected. Each value in this interval works for the two-train orders by taking $Q/P=17/19$ and increasing the price from the weak boundary as shown there. Holding $P=46,Q=40$ instead requires $C>25$ by [the fixed-rate test](FURTHER.md#further-purchases-with-two-units-at-135), while the ratio timer requires $C\le22$.

This comparison concerns fixed nonnegative sums of counts and credit gains on the unprobed records. A lookup using the sequence of arrivals, an intervention at the middle stop or a different instrument has different premises. The extra registrations are direct checks of the counts. They supply no independent unit of proper time.

Run `python3 -IBS gains.py` here. With the reference build tools use `python3 -IB gains.py --acquire` to repeat the five registrations on each purchase.
