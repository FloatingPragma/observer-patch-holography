# What the two clocks cannot tell without a third record

**2a and 2b · OW-27.** Ask 1128 how many receipts 1348 recorded strictly between its second and third receipts of a pulse. On one route the answer is **zero**. On another it is **three**. Neither observer can tell the two routes apart even from its entire local notebook. A single report from 1235 resolves the order in this experiment.

Repeat the test with the routes exchanged. No stationary clock comparison can cover both episodes if equal local histories give equal durations. The obstruction survives arbitrary memory, separate rates for the two trials, changes in the origins of the clocks and arbitrary waits between the probes.

[Complete local words and paths](reversal.json.gz) · [Native acquisition](acquire_reversal.py) · [Exact replay](reversal.py) · [Earlier short windows](BRACKETS.md)

## The observations

Use the bounded Level 202 preparation 1477, placement zero, one reserved unit per worker and [8,192 extra at each of 732 and 2124](RADIAL.md#the-two-source-control). Call 1348 A and 1128 B. At the first clearance A has 11,319 receipts and B has 12,925. Neither receives any direct funding throughout.

On separate copies X and Y launch one unit at each of 1140 and 1021 in opposite orders. Clear before each launch. Every payment has just one possible successor until collection. Match the signs of the directed contacts on the paying and receiving books.

| Copy | First launcher | Transfers received by A | Transfers received by B | Lengths of the two paths |
|---|---:|---|---|---|
| X | 1140 | 62, 68, 82 | 70, 74, 80 | 422, 769 |
| Y | 1021 | 35, 41, 43 | 3, 7, 47 | 393, 798 |

These numbers index transfers starting at one. The second path on each copy misses A and B. In X the second gap at A surrounds both gaps at B. In Y the second gap at B surrounds both gaps at A. Only the first path on each copy enters this comparison.

Restore the doors by a common purchase described below. Now A has 11,445 receipts and B has 13,060. Run the same two launches in the other order on each copy. **The two table rows exchange places.** In each episode the books at A match between X and Y from opening onward and likewise at B. They match through the end of the second episode too. No equality of gap duration *between* episodes is needed.

### A local check on agreement

A receives from 1469, 1465, 1235 and pays 1465, 1235, 1469. B receives from 1235, 1025, 1239 and pays 1025, 1239, 1235. Both receive mask 31 and marks (2198, 1879) during the first episode and (2342, 2020) during the second. The native instrument samples the carried pages before each payment. Even discarded entries agree across the two copies at both receivers. After each pair the fields used by further service match, including the next lane, door positions, masks, pages and marks. Thus the common intervening purchase sends identical payloads too. Its service order is never used as elapsed time.

**What 1235 adds.** Its first new receipt is from A on X and from 1124 on Y in the first episode. Its next issue goes to B in either case. This distinction reverses in the second episode. In a separate finite search, exclude A, B and 1235 as launchers. Among the remaining 6,423 sites, exactly eight single launches give these two ordered payer lists at A and B. The first payer at 1235 predicts the complete order of the six receipts on this set.

| First payer at 1235 | Launchers | Order |
|---|---|---|
| A | 1140, 1239, 1247, 1481, 1604, 1735 | A A B B B A |
| 1124 | 1021, 1124 | B B A A A B |

This was a search for a distinguishing comparison. The relay can show its record when the books are compared. Its incoming payer identity is not automatically carried on the next payment. The two local notebooks alone cannot determine the order.

## The clock implication

Let $a_1,a_2$ and $b_1,b_2$ be the positive durations between consecutive receipts on the respective clocks within the episode. Allow arbitrary functions of each observer's own history. If those histories suffice, the same durations apply on X and Y within this episode. Suppose an affine comparison over the six receipts converts one unit at B to $\rho$ units at A. Offsets are free. Write F for the first route from 1140 and G for the first route from 1021.

$$
 \rho_F (b_1+b_2)< a_2,\qquad \rho_G b_2>a_1+a_2,\qquad
 \frac{\rho_G}{\rho_F}>(1+a_1/a_2)(1+b_1/b_2)>1.
$$

Only positive causal separation is used. The first episode forces $\rho_Y>\rho_X$ and the second forces $\rho_X>\rho_Y$. Even a separate fixed rate for each copy times a common rate change for the second episode fails. No affine timing of the intervening purchase is required. With one equal unit per local receipt gap the lower bound on the ratio is four. Consequently the ratio $\rho_Y/\rho_X$ must drop by a factor greater than 16 between episodes in that equal-tick case. At least one of X and Y must change its relative rate by more than fourfold. Four is a sharp infimum for the six receipts per episode. Take $\rho_F=1/2-\epsilon$ and $\rho_G=2+\epsilon$ for arbitrarily small positive $\epsilon$, centring the shorter block inside the longer gap in each case. With arbitrary positive local durations that numerical margin is unavailable.

**Control.** Allow the comparison to depend on the relay report within each episode. In A units place A's three receipts at 0, 1, 2. Put B's at 1.25, 1.5, 1.75 on F and at −5, −1, 3 on G. Both orders fit using equal local ticks. Intervening payments can be ordered strictly between these dates. This is a witness for the six events per episode. It supplies no calibrated propagation times.

## An independent test with four angles per copy

The [two-moment transition test](TURN_SCAN.md) proposed for [another pair of clocks](TWENTY_SIGNS.md#an-independent-quantum-reading-without-a-memory-rule) would bypass every memory assumption here. On matched repetitions use an independent, positive unwrapped transition angle proportional to the local duration. Require a calibrated instrument that leaves the payment paths and exposures unchanged. A single wrapped fringe is insufficient. Denote by + the span of all three receipts and by 2 just the second gap. For each copy form

$$
 T_P=\frac{\theta_{A,G,+}\,\theta_{B,F,+}}{\theta_{A,F,2}\,\theta_{B,G,2}}.
$$

With each station's frequency held fixed across its two pulses this is the lower bound on the G rate divided by the upper bound on the F rate. A fixed rate on that copy requires $T_P<1$. Thus **before reading the fourth angle** one can predict that $\theta_{B,G,2}$ must exceed $\theta_{A,G,+}\theta_{B,F,+}/\theta_{A,F,2}$. For bounded errors use lower bounds in the numerator and an upper bound in the denominator.

Allow an unknown factor common to the second episode on both copies. The sharp test for the six receipts per pulse is now

$$
 T_X T_Y<1 .
$$

Indeed in duration units the episode factor must be greater than $T_X$ and less than $1/T_Y$. Every value strictly between them permits choosing the two rates on the first episode, then centring the contained blocks. In the product of the measured ratios even a frequency gain at each station that factors into a copy gain and an episode gain cancels. Independent changes on every pulse do not cancel.

If squared angles are within relative error e of squared receipt differences times such separable positive gains, the product is at least $16[(1-e)/(1+e)]^2$. Therefore even **60%** error cannot suffice. The endpoint is sharp for this comparison. Just above it assign both numerator readings on each copy their lower limits and both denominator readings their upper limits. Each measured interval is in a separate station and pulse combination, so these assignments are compatible with positive unmeasured gaps. No angles have been measured here. Any instrument driven only by the matching local entries with the same settings and preparation also has identical conditional readouts across the two copies. An independent timing channel would have to add information.

## Repeating the question without resetting a book

Choose nonnegative integer turns k with $3k_u-\sum_{v\sim u} k_v$ covering both launch grants, taking k zero at collection. The [construction](acquire_reversal.py) starts with demand one at each launcher and two more at 732, chosen to avoid grants at A and B. For a positive deficit add one turn there, remove three from that deficit and add one at each working neighbour. The resulting 133,206 turns cover both launch grants with 1,198 extra units left to admit. Give only those extra units after the first pair and clear.

The proposed total from the first pair and this purchase is 399,618 issues. Adding k full turns at each worker to the original joint purchase satisfies every balance, leaves the next doors unchanged and passes the [last-door forest check](RADIAL.md#audit). Earlier payments remain legal with later funding available in advance. The native acquisition confirms the counts, at both intake priorities and in both traversal orders. This construction restores the doors while retaining all intervening measurements.

### What happens on later visits to 1235?

At the final clearance the native comparison checks the bytes of all quantities which can affect ordinary service. They agree, including the next lane, hands, balances, signed counts, labels, pages and both propagated marks. The [ordinary rule](../../../service.c) appends to the signed books and the front histories without reading their old entries. Under common grants and common service choices the next issuers, recipients and carried data therefore agree. Induction gives the same future postings at A and B for every such continuation within the implementation's capacity. There is **no first differing receipt**. The old distinction at 1235 can still be read on comparison or used to select a different intervention.

Of 6,423 possible first single launches excluding A, B and 1235, exactly 19 visit 1235 once. All others miss it. For a repeat visit launch at 1140 and then 1021 on both copies, clearing between them. The first path misses all three. The second visits 1235 at positions 8 and 80, reaches A at 81 on A's local receipt 11,451 and visits 1235 five more times. The native continuation on both copies checks both paths, incoming pages and the complete A and B books for both priorities and traversals.

**Scope.** The result tests descriptions that treat every paid contact on these chains as strictly causal and reconstruct durations from the two local histories alone. A route-dependent comparison, further shared information, a changing geometry or a restricted class of physical signals can evade it. A direction selected by 1235 does not establish gravitational bending. Interpreting the changed comparison as a gravitational redshift would need a source control that separates it from this change of launch order.

Run **python3 -IBS reversal.py** here. Run **python -B acquire_reversal.py** in the simulator environment to repeat the native acquisitions.
