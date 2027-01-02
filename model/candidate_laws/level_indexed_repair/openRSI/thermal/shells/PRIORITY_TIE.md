# A changed payer tests a three-level clock

**2a and 2b · OW-03, OW-26 and OW-27.** On release **5401** observer **4720** changes intake priority. With one extra purchase it gets **4505** at credit 334 on ordinary priority and **4941** on reversed priority. Its untreated record is the same. If the [second prediction rule](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/TRANSFER_PLAN.md) explains the switch using elapsed time, a freely running three-level clock must err on the registered sectors at credits 330, 331 and 332 with **mean error probability above 7/12000**. No assignment of missed turns, rest frequency or contact prices is needed.

[Exact reader](priority_tie.py) · [Earlier rule](PRICE_LIMIT.md) · [Native purchases](PAID_RETURN.md) · [Autonomous or driven](EQUAL_STOPS.md)

## The rule matters

Use bounded Level 202, stock one, placement zero and opening 1477 with joint clearance of 8192 each at 732 and 2124. Release one grant on fresh copies. Take the first four successive gaps at 4720 on the untouched copy from credit 330 to 334 as a, b, c and d. Use the [same purchased readings E and L](PRICE_LIMIT.md#one-new-comparison) as before, on separate copies. Predict

* E if $c^2>5bd$.
* L if $9a>5b$, also on equality at reversed priority only.

With payment counts this predicts both answers on **all 43 releases under both priorities**. This rule was found after inspecting this panel. It is a control for the earlier linear rule. On 3508 the gaps in round trips are 5, 15, 20 and 11. The linear rule gives $17c-21d=109>0$. The new one gives $400<825$. It correctly predicts no. Both payment counts and the [least positive sector advances](SECTOR_PAIRS.md#a-counter-and-a-clock-hypothesis) give equal second fractions on the matching books at 5170 on 4947 and 5172. Thus the **5/76 separation depends on the first rule**. Payment counts alone test the new rule without assigning elapsed time.

**A changed preparation tests the predictor.** In the [transfer experiment](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/TRANSFER.md#change-the-clearance-first) clear one extra unit at 754 before 5401. The first three untouched gaps stay at 5, 9 and 16 round trips. At reversed priority the purchased fifth payer changes from 4941 to 4505. The two-gap rule fails to transfer. An ordered list of payments predicts the two outcomes without a timing rule.

## A necessity for the second rule

At 4720 on 5401 the untouched gaps count 10, 18, 32 and 38 payments. On a fresh copy give 4720 one unit after its seventh new posting. Payers at 334 and 335 exchange order when priority reverses. To explain the change of L with a priority-independent ratio $a/b$, the rule requires **$9a=5b$**. This is the only late tie on this panel in payment units. It predicts a last share $b/(a+b)=9/14$ in a [three-mean timing comparison](SPLIT_SCAN.md).

Now try to describe those three untreated stops by a single three-level clock evolving freely for these durations. Use one fixed preparation at 330, no intervening readout and the same detector at each stop on separate copies. The three sectors to be identified are distinct. The error bound below excludes certainty. Thus among clocks with certain sector readings, at most **85 of 86** release-priority pairs can have both purchase predictions correct under this rule. The least positive sector advances give exactly 85, missing ordinary priority on 5401 alone. They give a [sharp clock on these receipt gaps](SECTOR_PAIRS.md#a-counter-and-a-clock-hypothesis). The law's own counter can still advance on receipt. A priority response away from ties would also evade this argument.

**An independent route to the ratio.** The [local echo measurements](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/README.md) give 5 and 9 round trips without using either paid predictor if each compared group has a single effective date and directed durations transfer. Under those assumptions the three-level exclusion still follows when the purchase rule is dropped. At 5170 on 4947 and 5172 the same argument gives 1 and 3 round trips between the three marks. Those two short paths retrace every edge. Only comparisons at 5170 and 4945 are needed to equate the four round-trip prices, with no assumption on a directed loop.

## Finite errors without a frequency bound

Write the three times as $0,r\tau,(r+s)\tau$ with $(r,s)=(5,9)$. For any relative phase angle u, the reader proves

$$
 |1+e^{iru}+e^{i(r+s)u}|^2>C,\qquad C=21/1000.
$$

It expands $3+2(T_r+T_s+T_{r+s})(2x-1)-C$ for $0\le x\le1$, using Chebyshev polynomials. It checks positivity of every Bernstein coefficient after rational bisection on 18 subintervals covering the whole interval. For the [earlier gap ratio](THREE_STATIONS.md) $(1,3)$, ten subintervals give $C=4/15$.

Purify the initial preparation if necessary and let $w_j$ be its three spectral weights, allowing zeros. The three evolved vectors have Gram matrix $G=M^\dagger M$ where row j of M is $\sqrt{w_j}(1,e^{iru_j},e^{i(r+s)u_j})$ for eigenphase $u_j$. This requires a single unitary evolution with fixed generator. Then

$$
 \mathrm{tr}(G^2)=\mathrm{tr}((MM^\dagger)^2)
 \ge 9\sum_j w_j^2+C(1-\sum_j w_j^2)
 \ge 3+2C/3.
$$

The final bound is strict since the phase bound is strict whenever two weights are positive, and a single weight gives 9. For errors $e_i$ at the three stops, splitting an overlap by the detector effect for the first of two distinct outcomes and its complement gives $|G_{ij}|\le\sqrt{e_i}+\sqrt{e_j}$. Hence $\mathrm{tr}(G^2)\le3+8\sum_i e_i$. The mean error exceeds $C/36$, giving **7/12000** for 5 to 9 and **1/135** for 1 to 3.

**Timing error.** If $|b-9a/5|\le d$ and the spread of angular frequencies is at most W, the final phasor in each row comparison changes by at most Wd. The mean error is at least $\max(0,\sqrt C-Wd)^2/36$. Without a spread bound this estimate applies only to the exact tie.

Run **python3 -IBS priority_tie.py**. The measured premises are the signed purchases and untouched books. Transfer from the payment predictor to elapsed time and autonomous quantum evolution are explicit hypotheses.
