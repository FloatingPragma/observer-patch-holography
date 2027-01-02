# How much work can one payment deliver?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Suppose each station gives a credit a fixed local work value. With the proposed eight clocks, on at least one recorded link the receiver must get **over 23.69% more work** than the sender spends after accounting for redshift. This excludes passive transfer at those prices. Allowing prices to change gives a local test of the two source proposals.

[Complete turns](CYCLES.md) · [Signed books](cycles.json.gz) · [Exact replay](work_transfer.py)

## Reciprocal payments

Use the 104-purchase blocks at $X=2,3,4,317,723$, with X at 3 and $1040-X$ at 10. Compare like priorities. At all five settings the two books on each working link confirm payments **in both directions**. These include the path $19,8,21,38,23,40$ and the other path between 8 and 23 through 3 and 10. Collector exits have no such return.

In a stationary description let $F_j/F_i$ be the ratio of matched proper durations at j and i. Take $e_i>0$ to be the work one credit costs to issue and can supply on receipt in i's own units, constant within a block. Assume one credit is fungible at that station and a transfer has no extra source of power. In i's units the receiver's work is $e_j F_j/F_i$. Passive transfer therefore requires

$$
F_j e_j\le F_i e_i .
$$

The reverse payment forces equality. Connectivity makes $Q=F_i e_i$ common throughout a block. This needs no assignment of a returned credit to an earlier issue. Only ratios of F enter. Hidden fuel, distinct buying and selling prices or a changing conversion during a block can invalidate the test.

At 317 and 723 the receipts $(N_{19},N_{40})$ are $(13788,18660)$ and the reverse. If $T_i=g_i\sqrt{N_i}$ with fixed gains over matched stationary blocks, $e_{19}/e_{40}=T_{40}/T_{19}$ must decrease by a factor $1555/1149$. Neither endpoint can read the change from its first signed receipt, next issue and first opposite mark alone. A price set from just these records at each end would repeat.

## A sharp cost of holding prices fixed

Apply that clock hypothesis to all eight stations. Let L be the largest ratio of received to spent work in the same units on any directed working link in any block. Take fixed positive $p_i=e_i g_i$. On $i\to j$ the ratio is $p_j\sqrt{N_j}/(p_i\sqrt{N_i})$. Multiply by the reverse ratio at another setting. With A and B the lowest and highest X,

$$
L^4\ge\max_{i\to j}\frac{N_i(A)N_j(B)}{N_i(B)N_j(A)}.
$$

Equality is possible. Set $p_i=[N_i(A)N_i(B)]^{-1/4}$. Every count ratio is monotone or constant since the full-turn counts are positive affine functions of X. Thus the extreme settings suffice. The maximum is attained with i = 3 and j = 8. The minimum L is

* $(9358301/3996945)^{1/4}$ on the five recorded settings, about 1.2370.
* $(5211/1636)^{1/4}$ on the [full 1,041-setting prediction](CYCLES.md#why-104-works), about 1.3359.

This is a constraint on the interpretation. The signed books measure numbers of payments. No energy gain was detected.

## Can either source be additive transported work?

For this test use the spherical band $F_i^2=1-2M/R_i-\lambda R_i^2$ at fixed radii and common $\lambda$. Use this normalization of F for converting to geometrized mass M. Require that conversion separately. A common rescaling of F depending on X would change a claim about M across trials.

Even **one fixed local price** at station r excludes both fractions as additive work under the following assumptions, without any count clock. Keep passive transport and let changes in M come from a fixed weighted sum of the redshifted net grants at 3 and 10. The grant totals are $104X$ and $104(1040-X)$. Since $Q=e_r F_r$, for some constants

$$
M-M_c=(p+qX)F_r .
$$

For either [fraction hypothesis](CYCLES.md#which-source-can-fit), write $M=P/I$ with P and the donor issue count I affine and no common root. Then

$$
(P-M_c I)^2=(p+qX)^2 I\big[(1-\lambda R_r^2)I-2P/R_r\big].
$$

The five measured settings would force a polynomial identity of degree at most four. At the root of I the right side vanishes and the left side does not. This extends the [local bill test](COST.md#test-against-mass) to work exchanged between stations.

## A distinguishing reading if prices can change

Transport alone admits either source, by taking $e_i(X)=Q(X)/F_i(X)$ for any positive Q. For a stronger test choose one active donor d and count only its net spending $W_d=I_d-N_d$. All other contributions to mass must have a constant baseline $M_c$. Require **both** $M-M_c\propto W_d/I_d$ and $M-M_c\propto W_d Q$ with fixed positive conversions. Hence $Q\propto1/I_d$ on these positive purchases.

Use the square-root duration hypothesis at 19 and 40. Write $T_i=D F_i$ with a common block normalization D. The [two independent rows](AMPLITUDE.md#the-interval-from-the-records) force $D^2$ and $D^2M$ affine in X. Since $M=P/I_d$ with no cancellation, $D^2$ is proportional to $I_d$. Indeed clearing the denominator gives an identity of degree at most two, and evaluating at the root of $I_d$ proves it. Thus at either station $e_iT_i=QD\propto1/\sqrt{I_d}$.

Measure one credit's local work independently and multiply by the block duration on the same clock. From 317 to 723 the predicted ratio is

| Active donor | Issue counts at 317 and 723 | Later setting divided by earlier |
|---|---|---|
| 3 | 87,795 and 123,117 | $\sqrt{29265/41039}\approx0.8445$ |
| 10 | 123,117 and 87,795 | $\sqrt{41039/29265}\approx1.1842$ |

Even with 5% relative error on each product the two ratios stay on opposite sides of one. The replay realizes both alternatives on the zero-baseline examples in CYCLES. These are algebraic controls. A payment consumed during the trial need not represent stored active energy. The [grant price](COST.md) counts additional credits. The [passive detector bound](BOUNDARY.md) constrains a whole instrument on other intervals. Neither measures the local work of a credit. A physical claim needs that measurement, the same source and support throughout, the stationary interpretation and an independent mass conversion. Run `python3 -IBS work_transfer.py` here.
