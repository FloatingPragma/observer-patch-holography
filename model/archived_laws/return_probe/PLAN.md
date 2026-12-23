# Can another comparison separate the two preparations?

**2a · Observer measurements.** Return Probe is a proposed change to the pentagon detector of [Return Vote](../return_vote/QUANTUM.md). Its new hardware operates before the final word is written. The final OPH law remains open. This test concerns one family of sharp questions. It leaves the complete effect and update premises open.

## Preparation and decision

On the 20-home sphere take home 3 at corner 6. At each other corner use the smallest incident home. Retain the four consecutive words in its first two additions, including the two ends $u,v$. These denote physical signed filters. The scorer can recover them from the two readers' calibrated words. The outcome rule can compare proposals through the filters, without reading either address as a preparation label. Use the same axis $a$ at port 0 on every corner. The third addition reports plus, minus or zero. For $(a,a)$ and $(a,-a)$ the predicted answers are plus and zero respectively. Equal prior error on these two inputs must vanish. Processing the last ordinary Return Vote word alone has error at least $(7-\sqrt{5})/16$.

**1 · Substrate.** Keep the actual five-contact vote, including retries, for every corner. After success, before either author commits the fifth word, the two neighbouring commands drive the new comparator. Discard the provisional fifth result. Both authors expose the new command with the ordinary actuator. Code plus and minus as signed port 0 and zero as positive port 1. The scorer reads the agreed deliveries. The intervention is tied to a chosen home per corner. Other homes need not see that word last. Only the chosen home at each corner has the stated preparation. Its first four words must agree exactly with a separate run of the unmodified law at the same booking.

## How to build the comparator

Take two fresh independent ball proposals. The direction with the greater absolute projection on filter $p$ wins. Compare the signs from that winner at $p$ and $q$. By the [projected crossing calculation](../return_vote/A3.md), the probability of agreement is $(1+p\cdot q)/2$. The electronics never calculate this probability.

Route uniformly to one of three branches. Two branches make independent comparisons of $a$ with $u$ and $a$ with $v$. Two agreements give plus and two disagreements give minus. Otherwise retry. The third branch compares $u$ with $v$, applying a half turn around $a$ to the winning probe before the second sign. Disagreement gives zero. Otherwise retry. Use fresh probes and routing on each retry and retain both filters.

Write $R_a w=2a(a\cdot w)-w$ for this extra turn. The unnormalized probabilities of the three outcomes on one attempt are

$$
\frac{(1+u\cdot a)(1+v\cdot a)}6,\quad
\frac{(1-u\cdot a)(1-v\cdot a)}6,\quad
\frac{1-u\cdot R_av}6.
$$

They sum to $D/6$ with $D=3+u\cdot v$. Thus the attempt succeeds with probability at least one third independent of axis, and fresh retries stop almost surely. Divide the three numerators by $D$ to obtain the delivered probabilities. The attempt count can reveal preparation information. It is not a recorded detector outcome.

To compare with the [existing representation](../return_vote/QUANTUM.md), the squared norm of the symmetric projection of the two unit spinors is $D/4$. The squared overlaps of their product with $|a,a\rangle$ and $|-a,-a\rangle$ are the first two numerators divided by four. The orthogonal complement in the symmetric space has rank one. Subtraction gives the third probability. Thus the comparison realizes these three orthogonal projectors on that family of preparations. The proof uses the representation only after computing the response.

The half turn about a fivefold axis is extra apparatus. It is not one of the sixty frame changes. The route, access to the two neighbouring filters, independent probe supply and choice of addressed word are inputs. Do not transfer the original law's certification or refinement results across this intervention.

## Checks fixed before the new runs

Use 512 seeds 23125001 through 23125512, every corner, without dropping any outcome. Retain ordinary, changed and control histories separately. In the control omit the half turn. The two special inputs alone cannot reveal this omission. For all preparations score the two predictions on both instruments. Use the conditional likelihood of the sharper prediction against the control and the reverse likelihood on the control. Require a factor of 1,000 in each direction and report all forbidden outcomes. For this comparison condition only on the four words. The changed and control arms may share random draws. Each likelihood uses one arm.

Replay reversed processing order and check final agreement across all 20 homes. Reject on any discrepancy in earlier preparation, a single forbidden outcome under the claimed rule, a single wrong decision for the two specified inputs or any disagreement after transport. Report missing preparations explicitly. A random replay cannot prove the identity for every direction. Check the algebra independently against matrix projections on all 144 ordered input pairs and all 12 axes. The trials test implementation, using delivered words alone for scoring. They establish neither continued particle identity nor a physical duration.
