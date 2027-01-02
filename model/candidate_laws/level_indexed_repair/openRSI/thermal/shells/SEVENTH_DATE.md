# Does observer 23 date the seventh receipt at 40?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The full order of the eight books and even the proposed square-root periods leave the date of receipt 7 undetermined. Yet the sender's own counts give a test. On row 7, even allowing the retiming below, a fixed delay from completed payout to receipt requires a gap ratio above **28.19** at 23 on a clock that assigns the elapsed spans by completed intakes. Equal gaps instead require a delay spread above **60.04%** of the interval from 6 to 8 at 40.

[Signed records](seven.json.gz) · [Seven settings](SEVEN_PLAN.md) · [Original clock](SIX_BITS.md) · [Exact checks](seventh_date.py)

## A sender reading independent of the arriving mark

Use command, shift and route zero, thresholds 113 and 118, from first clearance. Check each priority separately. Match the sixth, seventh and eighth payments from 23 to 40 by directed ordinal on the first purchase. Observer 40 takes them at signed postings 11, 13 and 15. At 23 use the ends of the three payouts containing those issues. The [reader](seventh_date.py) checks these local boundaries by replay. A service step supplies no elapsed duration.

| Row | Issues at 23 | Ends of payouts at 23 | Intervening intake ends before and after the middle payout | Individual receipt counts |
|---|---|---|---|---|
| 4 | 27, 32, 37 | 29, 33, 37 | 31 then 35 | 2 then 2 |
| 7 | 28, 35, 41 | 28, 36, 42 | 30 and 34 then 39 | 4 then 3 |

Thus 23 can distinguish the two cases even before issuing payment 7, by counting intake completions since the end of payout 6. Neither clock's physical duration follows from that count alone.

## How much timing variation is needed?

Let T be the elapsed interval 6 to 8 on 40's clock and f the fraction elapsed at 7. Translate 23's two successive spans between payout ends to 40's units by any stationary comparison, obtaining s and t. Let $d_i$ be receipt date minus payout-end date after translation for payment i. The issue can precede the end of its payout. Therefore these are signed offsets unless delivery after the entire payout is established. They include any processing difference and need not be flight times. Put $D=\max d_i-\min d_i$.

Suppose s and t sum respectively m and n positive contributions, one per intervening completed intake, with largest at most K times smallest. This clock hypothesis must account for **all** time between the payout ends. Extra waits outside that account change the test. Then

$$
 fT=s+d_7-d_6,\qquad (1-f)T=t+d_8-d_7,\qquad
 u=\frac{m}{m+nK}\le p=\frac{s}{s+t}\le v=\frac{mK}{mK+n}.
$$

Since $(p-f)T=(1-p)d_6+p d_8-d_7$, a necessary condition independent of origins and translation factor is

$$
 D/T\ge\max(0,u-f,f-v).
$$

Here n is one, and m is one or two respectively. The following are strict lower bounds. For zero spread use $K\ge m(1-f)/f$ since both predictions date 7 early. For equal contributions use $D/T\ge m/(m+1)-f$.

| Row | Original K if D = 0 | Original D/T if K = 1 | K over the retiming if D = 0 | D/T over the retiming if K = 1 |
|---|---:|---:|---:|---:|
| 4 | 55.54 | 0.4823 | 27.55 | 0.4649 |
| 7 | 57.77 | 0.6332 | 28.19 | 0.6004 |

A verified bound on just one of these quantities limits the other. The readings alone leave variable handling and uneven contributions possible.

## The exact freedom to move receipt 7

Keep the [six-advance clock](SIX_BITS.md), including its aligned first receipts, on all seven settings and both priorities. At 40 change only two prices. In phase 1 add $\delta$ when the **last** five preceding bits are 00010. In phase 2 subtract $\delta$ when the **first** five of the six preceding bits are 00010. These conditions occur only at 7 and 8 respectively in every purchase. Both prices are set before the next arrival. The only endpoint date that moves is 7 in each purchase. All periods, all 103 clearance orders and both dates bracketing 7 stay fixed.

In 40's units set the first receipt to zero within each purchase. Date 6 is 0.044025827 and the original date 7 is 0.044198266. Put $a=0.000172439$. The predicted fractions are

$$
 f_4=\frac{a+\delta}{a+0.009577651},\qquad
 f_7=\frac{a+\delta}{a+0.004981718}.
$$

The exact open interval for this common change is

$$
 -a<\delta<\sqrt{144/150}\,(3/66-a)-0.044198266
 \ \simeq\ 0.000168956117 .
$$

For the lower bound receipt 7 must follow 6. Its latest predecessor at 19 is at most receipt 5, already earlier than 40's receipt 6. For the upper bound the first receipt of 19 reached by 40's receipt 7 is respectively 9, 9, 9, 10, 10, 9, 10. Row 6 gives the earliest translated date, the first term on the right. The following gap at 40 stays positive. Thus even changes of opposite signs of magnitude 0.00016 fit.

**Why other order comparisons cannot resolve this freedom.** Match every directed contact by ordinal and retain each book's order. The [path calculation](two_returns.py) propagates the latest reachable endpoint receipts along every predecessor in this finite acyclic order. Its answers agree with the carried counts on all purchases after subtracting counts at the cut and treating older reports as zero. Every endpoint comparison along a path is therefore covered by these marks, local order or the clearance cuts. A strict dating of that subset extends to the full order. Insert each undated posting after all its already dated ancestors and before all its already dated descendants, using arbitrary slack at a free end. This allows positive but otherwise unrestricted gaps. No additional durations of the other six observers are held fixed in this argument. A physical relation between local durations or a bound on delivery variation would be new evidence.

This freedom is for the seven specified settings. The [eighth preparation](TRANSFER_EIGHT.md) rejects the original prices and a [refit](REFIT_EIGHT.md) fails under the same memory assumptions.

Run **python3 -IBS seventh_date.py**.
