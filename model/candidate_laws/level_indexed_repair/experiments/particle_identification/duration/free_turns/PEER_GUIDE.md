# Can one observer read the change on two clocks?

**Observer 12 can distinguish all seven changes on at most two prepared copies.** It uses only the payers it hears before its first payment. A [comparison with four local reports](PEER_SERIES.md) gives the same answer on a separate release. The order prediction holds directly. Reading it as a change of duration requires repeatable delays.

This is level-indexed repair v0.1, bounded Level 202 q97, seed 1477. We supply the apparatus on copies of the same settled account. The two service orders give identical records. Counts here cover the specified cases on that account. They provide no sampling estimate for other preparations. Proper time, particle identity, rest mass and the final law remain open.

## 1 · What reaches 12?

From 170 one payment goes to 135 and passes the two clocks at 215 and 52. Call this the work route. A second payment goes to 131 and takes a separate route, the guide. Both reach 12, from 5 and 25 respectively. Before launch we pay for the turns and supply 16 empty contacts, including 266 on the work route. Nothing intervenes during the release.

In the [first experiment](PEER_GUIDE_PLAN.md) we bought two grants at 170. In the [second](PEER_JOINT_PLAN.md) we bought one each at 131 and 135. The latter two paid 170, which heard both before paying 135 and 131. Each experiment used 16 settings of the work route against seven settings of the guide. At the middle setting we repeated all 16 cases with only the work route funded.

## 2a · What the listener predicted

Let \(d=(n-10)+(m-17)\) be the number of extra steps on the two clocks. Let r count extra visits on the guide. Each step adds two contacts on its own route. This suggested a test of the order at 12. It assigns no duration to a contact.

| Test | Payers before 12 first pays 27 | First experiment | Second experiment |
|---|---|---:|---:|
| d below r | 5 | 48 | 48 |
| d equals r | 5 then 25 | 16 | 16 |
| d above r | 25 | 48 | 48 |
| Work route alone at r = 3 | 5 | 16 | 16 |

All 224 races and 32 controls matched. In particular a meeting means that 12 heard both before paying. Their receipts have an order.

**Hide both work settings.** Start with r equal to three. If both payers are heard, answer three. If 5 alone is heard, repeat with r equal to one. If 25 alone is heard, repeat with r equal to five. In the repeat answer r for both, one less for 5 alone and one more for 25 alone. This recovers d on both experiments using only the opening at 12. A single such comparison has just three outcomes, so two are necessary in the worst case. The four settings with d equal to three remain indistinguishable by this procedure.

## 2b · Does the guide itself keep the same increment?

**The first preparation failed an independence check.** In the [first archive](peer_guide.json.gz), turning 160 on settings 19 and 20 paid 123. This changed the descriptions of the passages into and out of 123 on the guide. At each r, eight of the sixteen races differed from the comparison with (10, 17). A correct order prediction can survive this interference.

In the [second archive](peer_joint.json.gz) we bypassed 123 and kept the guide length. The complete lists of passage descriptions between 131 hearing 170 and 25 hearing 10 now agree at each r across all 16 work settings. They also agree on seven separate purchases. These start with a single grant at 131 and send no work signal in the race. We retain the four turns at 166, 12, 27 and 71 that made setup payments to the guide. On each separate purchase 12 hears only 25 before paying 27.

Use the same positive additive delays for matching [local descriptions](PEER_MEMORY_PLAN.md) including the paid setup. Write \(G_r\) for the interval on the guide between the two receipts above. On each of the 16 meetings trace two paths from the receipt at 170 from 131 to the receipt at 27 from 12. The two durations are equal because both endpoints are shared. Strip the two calibrated intervals from the work path and the guide interval from the other path. The [reader](peer_guide_read.py) and [reverse trace](../../../../test_payment_series.py) agree on the remaining terms.

| Path | Intervals removed | Remaining passages, identical across meetings |
|---|---|---:|
| Through 135 | \(T_n\) at 52 and \(U_m\) at 215 | 31 |
| Through 131 | \(G_r\) | 3 |

Call the sums of the remaining terms L and R. Each meeting gives \(L+T_n+U_m=R+G_r\). Subtract the meeting at (10, 17). The [two clocks](PEER_SERIES.md) give the left side a change of \(dg\), where g is the common positive increment. Every r has a meeting at \(d=r\). Hence

\[
 G_r-G_0=rg.
\]

This transfers the increment to the seven separate purchases without equating the travel times of two signals issued at 170.

## Which durations are still free?

On the [corrected single work flight](PEER_SERIES.md), let B be the full return at 135. For the 1,096 releases here, before adding the [sixteen junctions](PEER_ARC.md), the exact joint range with the separate guide is

\[
 (B_{10,17}/g,\ G_0/g)\in(9,\infty)\times(0,\infty).
\]

The first strict inequality follows from the [two-clock lower bound](PEER_PHASE.md#how-long-can-the-return-to-135-take). The second follows from positive passage delays. To check sharpness we extended the [integer construction](peer_series_limits.py) to all 1,096 releases, including both guides and the controls. It checks 192,810 passages in 2,276 classes. Even uniform travel time allows the entire range.

* Use the earlier base dates and the [63 nonzero changes](peer_joint_lower.csv) for the enlarged comparison. Multiply the changes by \(x\ge0\). The reader checks \(g=64+x\), \(B_{10,17}=2688+9x\) and \(G_0=2495\) before the next two shifts.
* On both single work series and the first guide experiment move the initial payment from 170 to 135 earlier by \(y\ge0\). This increases B by y.
* In the second experiment move the opening payments into 170 and the immediate replies earlier by \(z\ge0\). Include only the funded sides in the controls and separate purchases. This increases G by z.

Each shift moves the issue and receipt together. The check verifies strict journal order and equal changes on every occurrence of each passage class for all three shifts separately. Their nonnegative combinations preserve the same constraints. As x grows the two ratios approach their lower limits together. Choose x large enough to put both below the desired pair, then raise each independently with y and z. An independent duration measurement would have to distinguish these assignments.

## Replay

From this directory run the following. The first command checks the archived journals. The last two execute the law in both service orders and compare the results with the archives.

~~~sh
python -IBS peer_guide_read.py
python -IB peer_guide.py
python -IB peer_guide.py --joint
~~~
