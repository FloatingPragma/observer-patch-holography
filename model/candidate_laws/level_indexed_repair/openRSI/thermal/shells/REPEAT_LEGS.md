# Two copies of the same payment route calibrate a full turn

**2a and 2b · OW-26 and OW-27.** Use the undisturbed [43 releases](RELAY_PAIR.md) on the Level 202 joint preparation 1477. Index new receipts at A = 5170 and B = 4720 from one. Write $A_{ij}, B_{ij}$ for positive elapsed readings between receipts i and j on each clock. At B, $P=B_{34}$ and $Q=B_{46}$. The following comparison requires no ball profile, known clock gains or common starting date.

[Exact replay](repeat_legs.py) · [Payments and delivered reports](relay_pair.json.gz) · [Ordered chains](common_rates.json.gz)

## What the books establish

On every release the directed leg between $A_3$ and $B_3$ repeats between $A_6$ and $B_6$ in the same direction. On 33 releases this goes six payments from A to B. On seven it goes eight from B to A, and on three it goes twelve from B to A. In addition the leg between $A_2$ and $B_3$ repeats between $A_5$ and $B_6$. At A the round from receipt two to three repeats from five to six.

Each leg starts with a receipt and ends with a receipt. Every relay in the two copies has the same incoming packet including mask, reporter marks and ten pages before discard. The next issued door matches at each step through the payment of the last receipt. The reader checks both priorities separately. Absolute credits, earlier history and versions can differ.

## A same-trial prediction

Suppose within one trial that a repeated leg takes the same elapsed duration in a common comparison. It suffices to match total time including all waits. One way is to price flights by directed payment and waits by the pair of incoming report and outgoing door at the worker. The prices may differ by trial. Comparing the first two legs and subtracting dates gives, with r the unknown positive conversion of A to B on this trial,

$$
 r A_{25}=r A_{36}=B_{36}=P+Q.
$$

In fact the local result $A_{23}=A_{56}$ only requires the repeated round at A. The second and third new credits are **217 and 218**, the fifth and sixth **220 and 221**. The full B interval runs from **332 to 335**. A fixed conversion over releases predicts that the ratios $(P+Q)/A_{36}$ agree on all 43, so one measured pair calibrates the rest. With a fresh conversion each time one may still eliminate it.

On the [19 matching inputs](NESTED_GAPS.md) there are two orders. On X the P interval strictly contains $A_2$ to $A_4$. On Y, $A_3$ to $A_4$ strictly contains P. Consequently

$$
 X:\quad \frac P{P+Q}>\frac{A_{24}}{A_{25}},\qquad
 Y:\quad \frac P{P+Q}<\frac{A_{34}}{A_{25}} .
$$

The two bounds are separated by the measured $A_{23}/A_{25}$. A prediction genuinely in the intervening open gap violates this calibration on either order. Affine translation suffices. The records alone do not measure either duration. A change in the elapsed cost of the two legs changes the equality by exactly their signed difference. One can lengthen a single wait on the later leg without changing any posting or flight.

## What remains free even with stationary local prices

Allow every worker a fixed positive handling time for each ordered payer and recipient, common across releases. Give every directed flight the same positive duration. Each receipt-to-receipt step then costs its handling time plus that flight. On the 19, **any prescribed positive vector of P readings** is possible. For each P the reader finds a handling triple occurring once in it and in no other P. Start every price tiny and increase only those nineteen times. The chain remains strictly ordered. In particular either [four-interval sign](FOUR_INTERVALS.md) fits.

Even **any prescribed positive vector of ratios $Q/P$** is possible, separately from the previous assertion. Set all prices to one. The triple (4509,4720,4505) occurs once in every Q and never in any P. Increase its time until every ratio exceeds its target. Correct 3699 first by raising its private P time. That triple (3892,3697,3892) does not occur in its own Q and can only increase other ratios. All eighteen remaining private triples occur in no Q, so correct their P values independently.

The [4300 test](SPLIT_SCAN.md#how-much-can-the-previous-payer-matter) gives a separate restriction on the same prices. A sharp sufficient bound uses one stationary duration per triple for the complete receipt-to-receipt step. In $S=425P_{3142}+448P_{4949}-179P_{3697}-791P_{4728}$ the positive coefficients after matching total 44,327 and the negative ones total −36,627. Thus $S>0$ if largest divided by smallest step duration is below $44327/36627$. At equality put the larger cost on every negative coefficient and the smaller on every positive one. Any still larger ratio allows $S<0$. A common flight shorter than the smaller cost leaves positive handling times.

## A separate consequence for independent radial clocks

Now add the [independent nonnegative profiles](COMMON_RATES.md) in fixed units at A and B, at any radii, with the relative gain absorbed into A. Allow an offset per release. Write $E_h=A_{36}-B_{36}$, $U_h=A_{36}+B_{36}$ and T for the sum using absolute coefficients in S. It suffices that $1000|E_h|\le U_h$ on just 3142, 3697 and 3892. With [the order notation](RELATIVE_GAIN.md) the reader checks on each of the 202 individual station balls

$$
\begin{aligned}
S-T/500\ \ge{}&
-409 E_{3142}+168 E_{3697}+127 E_{3892}\\
&+(409U_{3142}+168U_{3697}+127U_{3892})/1000\\
&+86 L(4941,1,5,1,6)+14 L(5873,4,5,4,6)+13 L(5632,7,5,7,6).
\end{aligned}
$$

Nonnegative combinations preserve this bound. The last three terms are strictly positive by their recorded orders. The discrepancy bounds make the rest nonnegative. Thus $S>T/500$ without sharing a spatial profile. The full ball at both stations counts every step and fits all 520 orders. Two calibration releases also supply P in S. This is a consistency test, with a distinct premise from an out-of-sample forecast.

Run `python3 -IBS repeat_legs.py` beside the archives.
