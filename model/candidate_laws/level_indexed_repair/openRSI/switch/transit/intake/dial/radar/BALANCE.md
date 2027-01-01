# Can three observers compare dates from their own records?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** On 24 trials observers reconstructed all 769 inputs to 131’s proposed clock from paired reports. One formula respects all recorded orders on 78 settings. Even fixing every receipt date leaves a range of possible dispatch times for each of 2,912 payments from 135 to 170.

[Replay](balance.py) · [Three local interval ratios](#a-test-that-survives-every-dispatch-placement) · [Earlier purchases](WITHIN.md) · [Flight bounds](BOUNDS.md) · [One payer](../returns/peer/drift/pulses/PAYER.md)

## What was changed

Use opening B after observer 18’s receipt 57. Move one unit from 46 to 14, then give each of the twelve buyers seven more. The following rows specify the final grants. For each new menu repeat every registration under both service traversals and require the same signed words. A credit counts receipts. A signed entry records either an issue or a receipt.

| Allocation | Settings | Purpose |
|---|---:|---|
| [Two different buyers](within.json.gz) | 18 | Original flight comparison |
| [Both to one buyer](concentrated.json.gz) | 12 + 12 | Predict the last three contacts, then reverse only 131’s receipt priority |
| [One to 135 and one to a buyer](funded.json.gz) | 12 | Test the previous price and offset on a changed payer |
| [One to 100 and one to a buyer](peers.json.gz) | 12 | Test revised dates and three reports at 131 |
| [Two to 135 and one to a buyer](four_reports.json.gz) | 12 | Repeat the heavier purchase with the three reports and the direct mark |

Index the receipts at 131 from 170 by $A_i$ and the receipts at 170 from 135 by $B_j$. For an event $e$, let $N(e)$ be the length of 135’s signed history reaching it, counting from the cut. The independent check matches directed issues to receipts by ordinal and follows the local books backwards. No scheduler time appears in the comparison.

**170 can read its input on arrival.** The latest credit from 135 less its initial credit is $m$. At $B_j$ the signed prefix ends at the matching issue, with $m$ receipts and $3j-1$ issues. Thus $N(B_j)=m+3j-1$. The [previous rule](../returns/peer/drift/pulses/DELIVERED.md) recovered all 456, 445 and 457 inputs on the last three menus. A separate forecast on the single extra at 135 put $N$ at receipts 13, 21 and 33 at 75, 123 and 195. The first two held throughout. The last held at buyers 14, 29, 31, 50 and 71. The other seven gave 196.

**131 can reconstruct its input after comparison.** Every path out of 135 first goes through 170, 100 or 174. At $A_i$ take each neighbour’s most recent reported credit. In that neighbour’s book find the last receipt from 135 through that credit. Map it to the matching signed issue index at 135, using zero if absent. The maximum is $N(A_i)$ since each such receipt carries its issue and every relevant path has one of these first receipts. This argument needs complete post-cut matches. All 384 maxima on the 100 menu agreed with the full order. Leaving out 170, 100 or 174 lost 372, zero or 12 answers respectively. On the final menu all 385 matched, including the extra pulse for buyer 50. The same omissions lost 381, zero or four answers. The three credits come from separate registrations on identical histories. Simultaneous access at 131 remains untested.

## What the third observer adds

Consider comparable dates on these stops, with $O$ a relative origin and $C$ the contribution per signed entry of 135.

$$
 t(A_i)=O+46(i-1)+C N(A_i),\qquad t(B_j)=40j+C N(B_j).
$$

Observer 135 needs only its own signed sequence. At entry $i$ let $j$ count its issues to 170 through that entry. Assign $Ci+40j-d$ on such an issue and $Ci+40j+K$ otherwise. The gap from the issue to its matching $B_j$ is then $d$. These are candidate conversions of local records. Only the order is measured. A strict assignment on the selected stops extends to all remaining entries by inserting them in causal order between their dated ancestors and descendants.

* **Initial fit.** At $O=117,C=20$ the first 42 settings admit exactly $43<K<47$ and $0<d<60-K$ in this family. On 0–14, $A_{32}$ at 5943 precedes entry 221 at $5900+K$. On the ordinary double grant to 50, entry 116 at $3080+K$ precedes $A_{16}$ at 3127. The issue gap requires $d>0$ and the preceding local gap requires $60-K-d>0$. All four limiting corners satisfy weak order. An interior point passes strictly, so affine interpolation gives the whole interior.
* **Failed transfer.** On ten of twelve single extras at 135 $B_{18}$ precedes $A_{14}$ at equal $N$. This requires $O>122$ at any price. The exceptions are 44 and 71. Revised values $O=123,C=22,K=50,d=1$ passed these orders and then all twelve fresh trials with the extra at 100.
* **Earlier records matter.** On A/long6-71, $A_{28}$ precedes $B_{33}$ and $N$ increases by two. Hence $O<78+2C$. The revision fails this earlier comparison. With one origin and fixed 46 and 40, the [3,275 earlier settings](../returns/peer/drift/pulses/PAYER.md) together with the first four menus admit the two pulse trains **exactly when $C>22$**. The replay checks weak inequalities at $O=122,C=22$. Every upper limit increases by at least the price increase and lower limits never increase. Thus increasing $C$ by any positive amount and $O$ by half as much suffices. This threshold covers pulse dates only and the listed preparations.
* **Combined fit.** $(O,C,K)=(123,23,50)$ and $(129,26,56)$ both pass all those pulse comparisons. They also pass the full third journal on the first 66 settings, for both $d=1$ and $d=2$. These fits use the outcomes. The earlier archive was checked on the pulse trains alone.

### One clock rule across all 78 settings

A [second extra unit at 135](../returns/peer/drift/pulses/FURTHER.md) changes the answer. We repeated those twelve preparations with two more registrations. The books and both original registrations matched. On buyers 50 and 71, $B_{17}\prec A_{13}$ at equal $N$, so $O>128$. Together with $O<78+2C$ this requires **$C>25$**. The heavier menu also rejects $K=56$ at $O=129,C=26$. In the trial with buyer 31, signed entry 196 at 135 precedes $A_{28}$ by $51-K$. Conversely, in the double grant to 71, $A_{32}$ precedes entry 221 at 135 by $K-49$.

At $O=129,C=26,d=1$ the exact common range is **$49<K<51$**. The replay checks weak order at both endpoints and strict order at $K=50$ on all 78. For each order relation its dated difference is affine in $K$. Thus every interior point works.

**The price threshold is sharp even with the entire third book.** Keep $K=50,d=1$. The replay verifies weak order at $(O,C)=(128,25)$ and strict order at $(129,26)$ on the 78 settings, plus the older pulse inequalities. Interpolate for $25<C<26$. Raising $C$ further preserves all orders since the coefficient at each dated event is the length reached at 135, including the event itself on 135. This result covers the listed preparations. The same formula [fails under repeated unit grants](../returns/peer/drift/pulses/FURTHER.md) when each new grant follows clearance. The two protocols differ.

### What can an independent clock at dispatch decide?

**All 2,912 dispatches can move independently.** Fix the 129, 26, 50 assignment with $d=1$ and any strict extension to every journal. Now allow separate issue times. A dispatch to 170 has just one input edge, from the preceding entry at 135. Its only outgoing edges go to the matching receipt at 170 and, if present, the next entry at 135. In all 78 settings neither local neighbour is another such dispatch. Relative to the date of $B_j$, the preceding entry is at $-16$ and the next, when present, at $+76$. Hence the **exact open interval** for this dispatch relative to $B_j$ is $(-16,0)$. Every choice in the product of these intervals preserves all direct inequalities with all other event dates fixed. Each endpoint violates a strict edge. Requiring the same delay on every payment restricts these choices to their diagonal.

At 135, consider entry 219 (receipt from 100), entry 220 (issue to 170) and entry 221 (receipt from 174) on 0–14. The two gaps are $16-d$ and $76+d$. Delays 1 and 2 predict **15 then 77** or **14 then 78**. The total is 92 in both. Even an exact date for every receipt leaves this split undecided under the stated assumptions. An independent phase reading at dispatch could test the split. Its availability and conversion to duration remain open. Nothing here selects a distance, gravitational time dilation or a source of attraction.

## A test that survives every dispatch placement

Use the last menu with buyer 0 and then 31. Each observer compares three **receipts**. Let its ratio be the later gap divided by the earlier one. A constant change of that observer’s unit or origin cancels. Here are the actual readings on the paired runs.

| Observer | Stops | Receipt numbers in both trials | Signed positions with buyer 0 | Signed positions with buyer 31 |
|---|---|---|---|---|
| 131 | $A_{10},A_{17},A_{28}$ | 59, 84, 121 | 70, 119, 194 | 70, 119, 195 |
| 170 | $B_{13},B_{21},B_{33}$ | 46, 67, 99 | 58, 101, 165 | 58, 101, 165 |
| 135 | Receipts immediately before issuing those three payments | 57, 82, 117 | 73, 122, 193 | 73, 122, 193 |

At 131 the reconstructed $N$ values are 74, 123, 194 and 74, 123, 196 respectively. Let $P$ be 131’s local pulse increment. The two predicted ratios are

$$
 r_0=\frac{11P+71C}{7P+49C},\qquad
 r_{31}=\frac{11P+73C}{7P+49C}.
$$

Consequently **$3r_{31}-2r_0=11/7$** for any common $C/P$. For the 46 and 40 comparison, $C>25$ implies
$50/1547<r_{31}-r_0<2/49$.
The other two observers should both find $(480+71C)/(320+49C)$ in both preparations. Their three dates differ by a constant within a run. This uses the non-dispatch part of 135’s formula. None of these predictions depends on where the intervening issues are placed.

**Two controls fail.** Counting receipts gives 37/25 twice at 131, and 32/21 against 35/25 at the other observers. Even a nonlinear function of 131’s receipt number alone, fixed across these trials, cannot give a positive split. Give each local receipt weight $r$ and issue weight $s$ instead, constant and nonnegative. At 131 the denominators are both $25r+24s$ and the numerators are $37r+38s$ and $37r+39s$. The identity demands $23s=16r$. This would split the ratios by $16/959$, below the lower limit for the 46 and 40 comparison.

These are predictions for independent readings on the three local clocks. The actual counts test proposed conversions. The fitted dates themselves cannot verify the duration predictions. The identity depends on a common linear price, an assumption that the causal order alone does not force.

## Can 131 read the ratio from its own journal?

**No, on the following choice of records and transferred clock rules.** Compare buyers 27 and 31 on the final menu. At 131 the initial local data, door list, first **195 signed entries** and all **98 delivered marks from 170** agree through $A_{28}$. The three reached lengths at $A_{10}, A_{17}, A_{28}$ are $(74,123,194)$ and $(74,123,196)$ respectively. These lengths use the disclosed records of other observers.

Drop the linear price and the numerical rates. Allow arbitrary $P,Q>0$ and even a nonmonotone function $f$ of the reached length at 135. Use $O+(i-1)P+f(N)$ at $A_i$ and $jQ+f(N)$ at $B_j$, with the same rates, function and relative origin across the following comparisons. Assume strict order. Write $G=f(196)-f(194)$.

| Preparation | Recorded order | Lengths at the two stops | Consequence |
|---|---|---|---|
| A/long6-71 or B/long6-71 | $A_{28}\prec B_{33}$ | 194, 196 | $G>O+27P-33Q$ |
| B/further7-50 | $B_{17}\prec A_{13}$ | 98, 98 | $O>17Q-12P$ |
| A/14 | $B_{36}\prec A_{30}$ | 214, 214 | $O>36Q-29P$ |
| B/14 | $B_{37}\prec A_{31}$ | 220, 220 | $O>37Q-30P$ |

The first three rows imply $G>15P-16Q$ and $G>3Q-2P$. Taking weighted averages with weights $(2,15)$ and $(3,16)$ respectively gives **$G>\max(13Q/17,13P/19)$**. Using opening B alone, the last row instead gives $G>4Q-3P$ and hence $G>\max(2Q/3,3P/5)$. If the relative origins vary by at most $h$ among the calibration trials, subtract $h$ from the bounds. Independent offsets without a bound are outside this argument. The test pair itself can use fresh origins since its readings are differences.

The first gap at 131 is identical in both trials and strictly positive. The second must increase by $G$. No deterministic rule operating only on the identical histories above can give those different ratios. Changing units or zero separately on each trial leaves the contradiction intact. This conclusion concerns what information a clock needs. It supplies no independent evidence that the proposed dates measure elapsed time.

**What separates the histories?** Registering 100 with 131 on matched copies first separates them at credit 107 (160 versus 161). Registering 174 instead first separates them at credit 121 (81 versus 84), exactly at the last stop. Either report distinguishes these two preparations. A single report need not price other preparations correctly. The replay uses the [original pulse comparisons](compared.json.gz), [reached lengths](../returns/peer/drift/pulses/payer.json.gz) and [new registrations](four_reports.json.gz).

## A delay that changes with recording priority

On the first 18 trials the last three direct contacts between 131 and 170 run out, back and out from 131. Observer 131 issues after credit 132, receives at 133 and issues after 135. Observer 170 receives at 110, issues after 112 and receives at 113. Each named issue immediately follows a local receipt.

The prediction for the twelve double grants held on nine. At 44, 46 and 71 a payment from 96 reached 131 at 133 and the return landed at 134. I predicted that reversing only 131’s priority would remove the delay only at 44. All twelve controls passed, with every other book unchanged. At 44 the two receipts traded places. At 46 and 71 a signed issue to 96 intervened. This isolates one position in the recipient’s journal. It leaves open how long the return took. Earlier in the same menu, on 29 and 50, dispatch 17 already lacks the recipient’s preceding record in its past, while dispatch 28 still includes it.

There is a clock test here even without shared origins. Let $a,b$ be the two successive gaps at 131 **between the indicated receipt credits**, and $c,d'$ the corresponding two gaps at 170. Assume positive comparable durations, allowing independent constant unit changes at the two observers. Write $A=a+b$, $B=c+d'$, $u=a/A$, $v=c/B$. The middle flight $F$ from issue to receipt must satisfy

$$
 0<F<\min(a-c,d'-b),\qquad F/\min(A,B)< u-v.
$$

The first and last deliveries go from 131 to 170. Subtracting the first pair of times and then the last gives the two strict bounds. Set $A=1$ and $B=\lambda$. For $\lambda\ge1$ use $u-\lambda v$ and for $\lambda\le1$ divide $\lambda(1-v)-(1-u)$ by $\lambda$. Thus the fractions alone require $u>v$. Constant time per receipt would give $1/3$ or $2/3$ at 131 against $2/3$ at 170. Both fail.

The limit is sharp for those fractions and order alone. When $u>v$ choose the three receipt dates at 131 as $0,u,1$ and those at 170 as $\epsilon,v+\epsilon,1+\epsilon$. Put the two outward issues halfway across their respective $\epsilon$ gaps and the middle issue at $v+2\epsilon$. For sufficiently small positive $\epsilon$ the dated events are in their recorded chain order and the flight approaches $u-v$. Other records can be inserted between them. This calculation assumes no particular rate formula from the preceding section.

Run `python3 -IBS balance.py` here to replay the proofs. With the reference build tools, `python3 -IB balance.py --acquire` regenerates the last four menus and checks the archived contents byte for byte after decompression.
