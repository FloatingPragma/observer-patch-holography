# What can two observers miss when both local tables agree?

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** On the same seventeen workers, change which grants at 37 go with which grants at 1 and 7. Every entry of the local report table at 33 stays fixed. So does every entry at 38. Both local triples, the work response, all 25 signed path means and the frequency of marking all five links agree. Yet the uncertainty of their joint answer changes to first order. **One comparison distinguishes this pair. How often did the links to 96 and 37 both carry a mark on the same trial?**

The [earlier controls](TOGETHER.md#controls-on-what-can-be-omitted) changed the weights of individual reports. Here a laboratory can buy the change by combining whole cycles, giving each completed trial one vote. A second purchase separates the cost of marking all five links. We also give a positive formula for the entropy ceiling using unsigned readings after two balance checks.

[Eight frequencies and the payer correction](OUTER.md) · [Replay](crossed.py) · [Eight new records](crossed.gz) · [Four earlier records](calls.gz) · [Reference law](../../../../SPEC.md)

## What is available before the answer?

Keep the [settled Level 2 seed 1492 opening](CALLS.md#local-decisions-and-the-comparison-at-33) with 14 million extra units at 58. Observer 33 receives one grant. A surplus travels until an unreplaced loss. Use each worker's own issues, three per turn, and match payments by endpoints and ordinal. The laboratory supplies the cleared cuts. At each cut let $h,k$ be the last doors at 33 and 38. The four bits $Y=(i,j,u,v)$ tell whether 96, 0, 35 and 37 respectively last paid inward. Write $S=1$ if $h=38$ or $k=33$. The two conditions cannot hold together.

The scorer gets **only $Y$**, then predicts $(h,k)$. The entropy $H=H(h,k\mid Y)$ is in nats on pooled trials. Giving the scorer a schedule label, payment history or phase changes the problem. A local directed table at 33 records $(h,i,j,\mathbf1_{k=33})$ and at 38 records $(k,u,v,\mathbf1_{h=38})$. Matching these tables does not make the complete histories equivalent.

A link is marked if either end last paid the other. Write $X,W$ for the numbers of marked exterior links at 33 and 38. Write $V_A,V_B$ for the indicators of all three local links marked, $U$ for all five, and $n=i+j+u+v=X+W+S-2$. Both local triple frequencies are held fixed in the comparisons below. At 33 the triple and work determinant are each $1/5$. Physical volume would need an independent calibration.

## Twelve purchases

Use the four [recorded rules](calls.py) at 1 and 7. At 37 use A, the D2 rule of one replacement on each collector issue numbered 1, 4, …, 37 in a repeating block of 40. For B move the replacement at 1 to 6. For C move the one at 7 to 2. The index is local to 37. The three periods measured in calls from 33 to 96, 38 and 0 are 123, 703 and 81. Each cycle has $N=3\,876\,195$ completions.

| Rules at 1 and 7 | All five on A | All five on B | All five on C |
|---|---:|---:|---:|
| Dp | 202119 | 203767 | 202750 |
| Dm | 199743 | 201389 | 200360 |
| Dp3 | 201897 | 203544 | 202527 |
| Dm3 | 199965 | 201612 | 200583 |

The eight B and C totals were predicted before acquisition. The measured prefixes at both receipt priorities and both traversals agree. The [closing argument](DENSE.md#why-the-boundaries-of-the-cycles-close) and [residue count](frames.py) give the full periods. Each arm returns to its starting hands and grant phase and the final call on it is a loss. Thus the laboratory can concatenate cycles at closed boundaries with sufficient storage. Only the prefixes were executed natively.

Here is a separate prediction for all 48 possible rows on each purchase. Use the measured inward rates
$$
 (16/41,13/27,144/329,20/47).
$$
For each pair of bits take the product of its two Bernoulli probabilities and add a correction times $(-1)^{\text{sum of the pair}}$. The two corrections come from counts of double replies with both calls in the same turn or with the second call one turn earlier.

* For $(i,j)$ divide by 3321. In row order the numerators (same, earlier) are $(-8,7),(8,-7),(-6,6),(6,-6)$. Use same for $h=0$.
* For $(u,v)$ divide by $47\cdot329$. In column order they are $(-13,34),(34,-13),(-13,-13)$. Use earlier for $k=35$.

Multiply the two corrected probabilities and normalize over legal rows. Indeed the left joint period is $\operatorname{lcm}(123,81)=3321$, coprime to the middle period 703. At 38 there are 329 turns with 37 repeating after 47. The shifted positions follow from the order of the calls at each cut. Skip a door pointing to an inward tip and the pair of doors pointing at one another. The replay compares every resulting count with the census. Both one-tip marginals of each pair before this filtering are independent of which shift was used.

## Two independent changes at fixed local readings

In each row buy 13 cycles of A, 13 of B and 21 of C. The $M=188N=728\,724\,660$ trials give exactly the [D47 report law](FRAMES.md#restoring-agreement-at-unchanged-rates), uniform in the legal centre doors given $Y$. The replay verifies this equality entry by entry. For each change below add or subtract the indicated outer product of row and column weights **in cycles**. Both signs leave all cycle counts positive. Both row and column totals stay fixed. Rational interpolations use repetitions of whole blocks.

| Change | Rows in table order | Columns A, B, C | Change in $M E(XW)$ | Change in $M E U$ | $M$ times the entropy slope |
|---|---|---|---:|---:|---:|
| Mixed pair | $(6,-6,-7,7)$ | $(1,0,-1)$ | $-12$ | $0$ | $12\ln(25/24)$ |
| All five | $(0,0,1,-1)$ | $(1,0,-1)$ | $0$ | $-12$ | $12\ln(144/125)$ |

Both changes preserve the two full local directed tables and every mean entry of the [signed path matrix](FRAMES.md#the-signed-comparison). The first changes **only** the four counts
$$
 \Delta C(0,35,i,0,0,v)=-12(-1)^{i+v}.
$$
Of the 31 inclusion frequencies only four change. They require the two links to 96 and 37, optionally either or both links to 0 and 35, and omit the shared link. The four counts each fall by 12. In particular the sum of the two local triples is fixed, while the sum of all ten three-link probabilities changes.

For the slope let $Z(Y)=(3-i-j)(3-u-v)-1$ count legal answers. The [conditional entropy identity](TOGETHER.md#a-ceiling-for-a-connected-group-of-observers) gives
$$
 H=E\ln Z(Y)-D,\qquad
 D=E_Y D_{\rm KL}\big(p(h,k\mid Y)\Vert\mathrm{Uniform}_Y\big).
$$
At the positive reference $D$ and its derivative vanish. In the first change the four counts multiply the logs of 8, 5, 5 and 3 respectively. For both changes the replay checks $\prod_r Z(Y_r)^{\Delta C_r}$ exactly. The two ratios are $(25/24)^{12}$ and $(144/125)^{12}$.

**The endpoint differences have the predicted signs too.** For either sign, $M D$ is bounded by $M$ times the full relative entropy to the reference by the chain rule. Using $\ln t\le t-1$ bounds this in turn by $\sum_r(\Delta C_r)^2/C_r<0.0003$ for the reference counts $C_r$. This is smaller than either positive slope in the table. As a control take
$$
 (6,-6,-8,8)\otimes(1,0,-1)-(6,-6,-7,7)\otimes(0,1,-1).
$$
Here both local tables, both mixed summaries and even the histogram of $n$ are unchanged. The slope is zero. At both endpoints the assignments for $Y=0000$ cease to be uniform, so entropy strictly falls. The ceiling alone cannot give the finite entropy away from uniformity.

## A positive ceiling from unsigned marks

At a shared mark, count absent exterior marks on the side **paying across**. Sum separately for each payer, entering zero when that payer did not pay across. On each of the twelve schedules, **each sum equals the number of cuts without a shared mark**. This is a check on the directed books.

For a proof let $P$ be the sum of the two exterior loss rates at 38 and $Q$ that at 33. Before normalization, choosing two exterior doors gives mass $QP$ by the pair product above. If $h=38$, the choices of $k$ give total mass $P$ and the expected number of absent exterior marks at 33 is $Q$ before summing those choices. For $k=33$ exchange sides. Thus both sums have the same unnormalized mass $QP$. This argument permits shifts preserving the one-tip marginals within each side. Mixtures preserve both equalities.

Let $B$ indicate both inward replies on at least one side. On each cut
$$
 V_A+V_B+(4-n)S-2-B
$$
is $-2$ without the shared mark and otherwise equals the absent count on the paying side, by direct enumeration. The balance just checked therefore gives $E B=E[V_A+V_B+(4-n)S]-2$. This is an identity of **means**. For other preparations check the balance before using it.

For a control on this premise, start with the reference. Move mass $t$ from $(38,35,1,0,0,0)$ to $(38,35,0,0,0,0)$ and from $(0,35,0,0,0,0)$ to $(0,35,1,0,0,0)$. These legal reports preserve the separate distributions of $Y$ and $(h,k)$ and increase the summed absent count by $t$. In particular those separate distributions cannot certify the substitution. This is a control on report laws, with no claim that the twelve schedules implement it.

Substitution in the [exterior cost](TOGETHER.md#four-exterior-replies) gives the exact result
$$
 \begin{aligned}
 H&+\ln(8/5)\,E n+\ln(25/24)\,E\binom n2+\ln(144/125)\,E U\\
 &+\ln(3/2)\,E[V_A+V_B+(4-n)S]=\ln18-D .
 \end{aligned}
$$
The fourth reading needs the coincidence of $S$ with $n$. It can be counted as the two local triples plus the shared mark itself plus each occurrence of a shared mark alongside a missing exterior mark. All these are local readings. The only extra comparisons in this formula beyond the two local unsigned tables are $E(XW)$ and $E U$, since $\binom n2$ expands with just one mixed term $XW$.

## Which coefficients are forced?

At this reference suppose the entropy plus a differentiable function of the four displayed mean readings must be stationary under all these cycle changes at fixed local triples. Its four partial derivatives **must** equal the displayed logs. Count the seven columns
$$
 1,\ V_A,\ V_B,\ n,\ \binom n2,\ U,\ B
$$
over each cycle. For the first seven schedules in row order, A through C within each row, the determinant is $-2422504596471965280$. Thus all four last means can vary independently to first order with both triples fixed. Indeed invert this integer matrix to prescribe any rational change in column totals with the first three zero. Both signs of sufficiently small multiples are available at the positive reference. The fourth mean in the formula differs from $E B$ only by a constant. This argument fixes the local derivatives on this menu. It does not select a unique nonlinear extension.

In particular the histogram of $n$, the mean of $S$ and both local triples together are insufficient. The first three moments $E n,E\binom n2,E U$ fix the histogram since $0\le n\le3$, and $E S$ stays fixed over all twelve schedules. The fourth mean can still change. Even both complete local tables together with $E U$ miss the first change in the table above.

There is a cost to replacing $E U$ by four separately priced mixed pairs. At fixed local tables let $x,y,z,w$ be changes in pair frequencies on the four exterior door pairs $(96,35),(0,35),(96,37),(0,37)$. Cross the two row vectors of the table with each of $(1,0,-1),(0,1,-1)$. The four vectors of changed pair counts have absolute determinant $12^4$, with $\Delta E U=-x-2y-w$ on these directions. Since $\Delta E(XW)=x+y+z+w$, the required four derivatives would be
$$
 (L_2-L_3,L_2-2L_3,L_2,L_2-L_3),
 \qquad L_2=\ln(25/24),\quad L_3=\ln(144/125).
$$
Three are negative. Keeping the five-link comparison permits the positive formula above.

## A recorded failure of the balance

Use the old [A and A2 purchases](CALLS.md) in `calls.gz`. These names refer to whole preparations, distinct from column A above. On both priorities the same four tip return fractions give the following counts.

| Purchase | Trials | Absent at 33 when paying across | Absent at 38 when paying across | No shared mark |
|---|---:|---:|---:|---:|
| A | 792153 | 287974 | 287707 | 287297 |
| A2 | 7921530 | 2876931 | 2876931 | 2876931 |

Let $m$ be the trial count and $e$ the sum of the two absent columns minus twice the last column. For arbitrary legal reports the right side of the unsigned formula is $\ln18-D+(e/m)\ln(3/2)$ by the pointwise identity above. On A, $e=1087$. For each directed row $r$ with count $c_r$ let $f_Y$ count its exterior class. The exact replay gives
$$
 mD\le \sum_{r:c_r>0} c_r\left(\frac{c_r Z(Y_r)}{f_{Y_r}}-1\right)<170<1087/3
$$
using $\ln t\le t-1$. Since $\ln(3/2)>1/3$, the unsigned score including entropy **exceeds** $\ln18$ on A. A2 restores balance at unchanged rates and still has nonuniform conditional answers. Keep the payer correction unless balance is established on the preparation used.

Run `python3 -IBS crossed.py` for the exact checks and `python3 -IB crossed.py --acquire` in the model environment to repeat B and C. The [A records](calls.py) have their own replay. These are conditional entropy and information costs. Identifying the entropy, the volume constraint and an independently measured geometric area in [OPH-15](../../../../../REQUIREMENTS.md) remains open.
