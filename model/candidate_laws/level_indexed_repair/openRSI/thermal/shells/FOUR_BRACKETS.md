# A return at credit 21 and a faster five-payment path

**2a and 2b · timing test for OW-27.** Observers 1364 and 1251 can leave every wait before dispatch free. Four recorded payments then single out **credit 21 at 1364** for a later return, provided completed intakes follow affine credit clocks and delivery takes a constant time in each direction. The return checks out. The next outward payment fails the same test. A five-payment path in the two books' causal past also rules out interpreting both direct delays as reciprocal flight times.

This is a retrospective search for short comparisons in the [signed records](load.json.gz). The result concerns a finite interval. The clock and delay hypotheses come from the proposed comparison.

## What each observer reads

Use the [265 loads](WORK_LOAD.md) on the bounded Level 202 patch, opening 1477, placement zero, before top-up. Use the reduced purchase of 186 units or add one at 1574 to make the internal move. Neither A (1364) nor B (1251) receives a direct grant. Start their credits at the purchase. Match each directed payment by ordinal and payload.

A starts empty. Its first two receipts fund one issue. B starts with one unit. From then on each intake of one to three units at either station funds a payout of that size. Read the **completion** of each nonempty intake or payout. The two numbers around a dispatch are the completed intake credits immediately before and after the payout containing it. The receiving number is the credit at completion of the intake containing the payment. Priority can change the position within an intake.

| Directed ordinal | A dispatch between | B receives at | B dispatch between | A receives at |
|---:|---:|---:|---:|---:|
| **1** | 4, 5 | 1 | 3, 4 | 8 |
| 2 | 6, 8 | 3 | 6, 7 | 10 |
| 3 | 9, 10 | 6 | 9, 10 | 13 |
| **4** | 12, 13 | 9 | 13, 14 | 16 |
| 5 | 15, 16 | 13 | 15, 16 | 18 |
| 6 | 18, 19 | 16 | 18, 19 | **21** |
| 7 | 21, 22 | **19** | | |

Both priorities and both purchases give the table. The two directions count independently. In particular B receives A's sixth payment at 16, before B's sixth payout to A after 18.

## What four payments fix

Label A's intake at credit $i$ by $i$ and B's at credit $j$ by $\theta+rj$ in A's units, with unknown $r>0$ and offset $\theta$. These labels compare two clocks. For a payout reaching the other station let $f,g>0$ be the respective delays from payout completion to intake completion, fixed separately for A to B and B to A. Put $s=\theta-f$ and $z=\theta+g$.

An A dispatch arriving at B credit $j$ must lie at $s+rj$ between its two recorded limits. A B dispatch arriving at A credit $i$ must lie at $i-z$ in B's scaled units relative to its own origin. Use only ordinals 1 and 4 in each direction. A's fourth lower limit and first upper limit, then B's first upper limit and fourth lower limit, give

$$
12-9r<s<5-r,\qquad 8-4r<z<16-13r .
$$

Hence $7/8<r<8/9$. The sum of the two delivery delays satisfies

$$
3-3r<f+g=z-s<4-4r,\qquad \boxed{1/3<f+g<1/2}.
$$

The bounds allow every strictly positive wait between receipt and payout consistent with the brackets. For the sixth exchange the elapsed interval from A's payout to A's returning intake is $21-s-16r$. B's handling takes $21-z-16r$, leaving exactly $z-s$ after subtraction.

## Two checks without choosing a rate

* **Return.** Withhold A's receipt of B's sixth payment. B dispatches between 18 and 19, so the receiving credit $n$ satisfies $8+14r<n<16+6r$. Thus $81/4<n<64/3$. The only integer is **21**, as recorded.
* **End of the fit.** A's seventh dispatch between 21 and 22 would require a receiving credit $1+16/r<n<9+10/r$. Hence $19<n<143/7$, forcing **20**. B records **19**. Continuing with the same two affine clocks and fixed delays fails even with unrestricted waiting before payout.

## What separates the two directions

After A completes intake 8 it pays 1485. Follow the next payments along 1485 → 1586 → 1463 → 1344 → B. The last closes B's intake 4. The two endpoint postings are 13 at A and 7 at B. Each intermediate dispatch follows the preceding receipt. This establishes causal order without requiring the payments to carry a readable report.

This path gives a strictly positive interval $D=\theta+4r-8$. Then

$$
 f>D+3-3r,\qquad D+g<8-9r .
$$

Since $r>7/8$ gives $3-3r>3(8-9r)$, the forward delay exceeds three times the sum $D+g$. In particular $f>1/3$, $g<1/8$ and $f>3g$. Identifying the direct forward delay with the earliest possible flight between stationary endpoints would contradict that order if every leg respects the same travel bound.

**If there is a reciprocal flight component** $d>0$ in each direct delay, with arbitrary nonnegative extra time after dispatch, then $d\le g$. The forward extra time exceeds $f-g$ or equals it, and $f-g>6r-5>1/4$. This floor is sharp. A strictly positive physical flight time has no measured lower bound here. The identified sum concerns delivery, including registration. An independent registration reading, a light signal and a bearing on the same source are separate requirements for gravity.

## Why the bounds are sharp

The exact region through payment six in both directions is the two open intervals for $s,z$ above with $8-4r<\theta<z$. Necessity follows from the four payments, the indirect path and $g>0$. For sufficiency, mark the completed intakes at A from 4 through 21 and B from 1 through 19, and the twelve corresponding payout completions. Keep every local precedence and every signed issue to receipt link. The check also places payouts at A and B before the recipients' corresponding entries and each incoming transfer's issue before the start of the intake there.

Interpolate $r$ between its limits, then $s,z$ between theirs, then $\theta$ between its limits. Each dated difference is affine separately in the four interpolation fractions. The [reader](four_brackets.py) checks all inherited comparisons weakly at the 16 corners and strictly at the centre. Every interior comparison is therefore strict by interpolation. Undated postings fit by inserting sufficiently small positive increments in dependency order. The limiting values of $f+g$ and $f-g$ occur at corners approached from inside. For the last floor take $d=g$.

Run **python3 -IBS four_brackets.py** here. The check uses all 30,950 signed postings on the reduced purchase and 31,050 on the internal move, at each priority.
