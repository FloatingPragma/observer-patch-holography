# Two flights in a single run

**2a and 2b · bounded Level 202 · seed 1477 · q97.** In 12 of 18 fresh trials the same purchase supplies the rate comparison and the later flight test. The observers may choose different clock rates on every trial. In the other six, the same twelve credit readings permit either flight ordering even at fixed pulse dates.

[Clock family and earlier controls](DISPATCH.md) · [Signed records and direct marks](within.json.gz) · [Replay](within.py)

## What 131 and 170 read

Use opening B after 18’s credit 57 and the ordinary priorities. On top of the standard purchase with one unit moved from 46 to 14, give every buyer seven more units and two chosen buyers one additional unit each. Select two from 0, 5, 12, 14, 25, 27 and 46. Exclude the earlier pairs 0–5, 12–14 and 25–27. We selected these stops on those three earlier pairs and three single grants.

As before $A_i$ is the $i$th receipt at 131 from 170, $D_i$ the corresponding issue at 170 and $B_j$ the $j$th receipt at 170 from 135. Each observer counts after the cut. The following forecast held on **all 18** new pairs under both service traversals.

| Receipt at 131 | Own credit | Latest from 170 | Receipt at 170 | Own credit | Latest from 131 |
|---|---:|---:|---|---:|---:|
| $A_{10}$ | 60 | 46 | $B_{13}$ | 48 | 60 |
| $A_{17}$ | 85 | 68 | $B_{21}$ | 68 | 84 |
| $A_{28}$ | 121 | 100 | $B_{33}$ | 101 | 120 |

The first row orders $A_{10}$ before $B_{13}$. In the second row 170 issued payment 17 after $B_{21}$. In the last row it issued payment 28 before $B_{33}$. Matching signed entries confirms both dispatches. Thus the flight comparison excludes the sender's wait.

## One assumption removed

Let $X$ be the lengths of the signed histories of 77, 106, 50 and 71 in the causal past of each pulse. Compute them when the observers compare books. The two $X$ values within each of the first two rows agree on every trial. They also agree in the last row on exactly the 12 pairs without buyer 46.

Give each pulse a local contribution with increments $P$ at 131 and $Q$ at 170, an arbitrary origin at each reader and a common contribution $f(X)$. All these choices can change between purchases. Within a matched row, the contribution $f(X)$ cancels.

* On the 12 trials, $A_{10}\prec B_{13}$ and $B_{21}\prec A_{17}$ require $7P>8Q$.
* The dispatch interval lies strictly inside the interval from $B_{21}$ to $B_{33}$. The change in flight time therefore obeys
$$
F_{28}-F_{17} > 11P-12Q > 4Q/7.
$$

Even constant local increments can be relaxed. After subtracting the common contributions, let $P_1,Q_1$ be the positive mean increments between the first two rows and $P_2,Q_2$ those between the last two. The sign follows whenever $P_2/Q_2\ge(21/22)P_1/Q_1$. Indeed the first ratio exceeds $8/7$, so the second exceeds $12/11$. What remains to test physically is that common contribution and the stability of the residual local rates **within** a trial.

## A test that needs no common unit

There is another matched pair on all twelve trials. $B_3\prec A_2$ with the same four prefix lengths, $(30,11,40,44)$. Together with $A_{10}\prec B_{13}$ it requires $8P<10Q$. This gives a test of the constant-increment family using only ratios on each observer’s own clock.

Call the two elapsed intervals between successive rows $a_1,a_2$ at 131 and $b_1,b_2$ at 170. Write $R_A=a_2/a_1$ and $R_B=b_2/b_1$. In comparable units the matched contributions cancel, giving

$$
a_1-b_1=7P-8Q>0,\qquad
3(a_2-b_2)-7(a_1-b_1)=4(5Q-4P)>0.
$$

So $R_A$ is a weighted mean of $R_B$ and a number strictly above $7/3$. In particular **$R_A>\min(R_B,7/3)$**. Neither reader needs the other's conversion to test that inequality.

| Candidate duration at the three stops | Intervals at 131 | Intervals at 170 | Ratio at 131 | Ratio at 170 |
|---|---|---|---|---|
| Own receipt ticks | 25, 36 | 20, 33 | 1.44 | 1.65 |
| [Longest payment path](../returns/peer/relay/contact/README.md#what-the-path-length-measures) between stops | 42, 74 | 40, 78 | 37/21 | 39/20 |

**Both readings fail the inequality on all twelve trials.** The first counts each observer’s native receipts. The second is reconstructed from matched payments, restarting the count at each interval. No constant rescaling of either reading supplies the elapsed intervals of this family. An independent clock could test which account describes its measurements. The duration interpretation of the flight bound remains conditional.

## A control with one different issue

Compare 0–12 and 0–46. The table agrees, and four further marks at the last row also agree. In separate native registrations 131 receives credits 227 from 50 and 120 from 106. Observer 170 receives 179 from 77 and 216 from 71. Yet the later comparison of the signed histories finds a difference.

| Extra buyers | $X$ at $A_{28}$ | $X$ at $B_{33}$ |
|---|---|---|
| 0 and 12 | 270, 190, 334, 336 | 270, 190, 334, 336 |
| 0 and 46 | 270, 190, 334, 335 | 270, 190, 334, 336 |

Entry 336 at 71 is an issue to 100. It advances the signed history without advancing 71’s receipt clock.

Keep the [four-reader formula](DISPATCH.md#how-the-dates-were-chosen-and-tested), varying only the coefficient $c$ on 71’s signed entries. The earlier 3,257 settings and these 18 admit **exactly $c>21$**. On opening A with seven extra each and one more at 44 and 71, the ordered gap from $A_{20}$ to $B_{24}$ is $c-21$. The replay checks weak order at 21 and strict order at 22 throughout. Every gap is affine and nondecreasing in $c$ because reached histories are nested on ordered events.

On 0–46, the change in flight exceeds $26-c$. At $c=30$ the sign is free. On **all six** trials with 46, the replay holds every pulse date fixed and places issue 17 half a unit before arrival. Issue 28 can lie a quarter, a half or three quarters of a unit before arrival. The replay checks every predecessor relation through the full signed books. The three choices give shorter, equal and longer flights.

Run `python3 -IBS within.py` in this directory. To repeat five paired registrations and both service traversals use `python3 -IB within.py --acquire`. The 18 trials all admit the previously chosen pulse formula. The experiment has no independent calibration in seconds or matched gravitational source.
