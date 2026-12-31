# How long do the two returns take?

**On the shortest corrected work route the two inner returns together take more than 22 increments.** With the supplied launch orders they take less than 27. Both limits are sharp under repeatable delays. The entire trip has no finite upper limit. The same records fix differences in duration while allowing different durations for a given flight.

This is level-indexed repair v0.1 on copies of the settled bounded Level 202 account q97, seed 1477. We supply the mounting, grants and controller. Counts cover the specified cases on this preparation. The two service orders agreed through settlement. The final law, proper time, particle identity and rest energy remain open.

## 1 · What moved?

On the [corrected work route](PEER_SERIES.md) a single additional payment passes 215 and 52 between two receipts at 135. A withdrawal changes the work price at each mark. A replacement restores the later records. The test identifies what the extra payment can buy. It cannot tell a replacement from the original.

| Receiver | Start and finish, by payer | Interval |
|---|---|---|
| 52 | 33 then 79 | \(T_n\), with n from 10 to 13 on the work route |
| 215 | 264 then 260 | \(U_m\), with m from 17 to 20 on the work route |
| 135 | 170 then 100 | \(B_{n,m}\), including the other passages C |

An increment \(g=T_2-T_1\) compares separate releases on the instrument at 52. Call the shortest return tested here at 215 V. Its four passages include a visit to 315.

## 2a · Who paid before the first issue?

At 106 the [20 opening predictions](PEER_WINDOW_PLAN.md) held. With both grants at opening, 106 heard 77 alone below n equal to three, both 77 and 139 at three and 139 alone above three. Waiting for 215 to hear 264 before buying the second grant produced **the same released books everywhere**, at all five settings. Waiting instead for 215 to hear 260 moved the meeting to one. Starting on the other side and waiting for 52 to hear 33 moved it to four.

The [first transfer](PEER_ARC_PLAN.md) gave all 52 predicted intakes. One planned finish failed. At 229 the first issue went to the boundary in all four trials. In the two meetings the second went to 182 from the same intake. Using that receipt works retrospectively.

The [repeat](PEER_ARC_REPEAT_PLAN.md) changed the feeder at 135 and added twelve contacts on the side of 52. All 64 intake predictions held at the sixteen new comparison settings. Each first issue reached a listener. The argument below uses this repeat alone for the transfer. No controller intervenes after these releases.

## 2b · What follows for durations?

Assume a common additive scale with positive delays that repeat for identical [local histories](PEER_MEMORY_PLAN.md) at the ends of a passage. Keep the paid setup, local grants, ordered entries, intake groups and issue positions. Dependence on unrecorded conditions could invalidate this assumption. A meeting means both receipts precede a payment from their intake. It says nothing about simultaneity.

### Transfer without triggers

The [earlier comparison](PEER_CROSS.md) gives \(T_n=T_1+(n-1)g\) with \(g>0\). Write \(R_u\) for the return at 215 on the new apparatus. At each junction compare two meetings between **the same endpoints within each release**. Start when 135 hears 100. Finish on delivery of the junction's first issue. From the two paths subtract the terms inside the returns. The remaining passage counts on each side match across the two meetings, including all setup histories. Calling their durations L and H gives

\[
 L+T_1=H+R_k,\qquad L+T_2=H+R_{k+1}.
\]

Hence \(R_{k+1}-R_k=g\) for every k from 2 through 17. The four passages of \(R_2\) match V. The passages of \(R_{15}\) through \(R_{18}\) match \(U_{17}\) through \(U_{20}\) on all sixteen corrected work releases. So

\[
 U_m=V+(m-4)g,\qquad B_{n,m}=C+T_1+V+(n+m-5)g .
\]

For example, \(U_{20}>16g\) whereas \(T_{10}<16g\) by the earlier \(T_1<7g\) bound. This comparison needs no controller order.

### What the controller adds

Measure both tails to the receipt at 143 from 106. Call the eleven passages after the return at 52 A and the fourteen after the return at 215 H. Both lists match at all four meetings. Suppose the trigger precedes the first issue it funds. The wait to delivery of that issue is then strictly positive.

* When 215 hears 260 first, wait p to the receipt at 52 from 33. At the meeting \(H=p+T_1+A\).
* When 52 hears 33 first, wait q to the receipt at 215 from 264. At the meeting \(T_4+A=q+V+H\).

Subtracting gives \(V+p+q=3g\). With the [separate ordered comparison at 52](PEER_SCALE.md#keeping-the-whole-paid-preparation) this gives

\[
 0<T_1/g<2,\qquad 0<V/g<3,\qquad
 n+m-5 < (T_n+U_m)/g < n+m .
\]

The upper limit applies to the **sum of the inner intervals**. It does not bound C. The controller's order is supplied separately. A released journal cannot distinguish the two openings that gave the same books.

## Are tighter limits possible on these records?

The [integer check](peer_arc_limits.py) starts with the [earlier 1,096 releases](PEER_GUIDE.md), six ordered comparisons at 52, the 20 openings and both transfer routes. The [fourteen additional crossings](PEER_RING.md) give 1,252 releases in all, with 214,809 passages in 3,380 classes. The following construction gives every pair in the open rectangle above, even with one uniform transit time.

1. Assign an integer rank to each payment from journal order and the launch inequalities. Every timed passage advances one rank. Order tied entries using a height h from zero to seven fixed by the payer, receiver and whether this payer appeared in the receiver's setup. Give each receipt date \(32k+h\) at rank k and date its issue 16 earlier. These are possible dates consistent with the books. They have no connection to a global clock.
2. Each of the first four numeric columns after delivery in the [table](peer_arc_limits.csv) specifies a shift of the passage delays. Identify a class by one occurrence, use its entry everywhere and give omitted classes zero. Shift both ends of a payment together. The check constructs shifts whose differences give the entries and never reduce any local or trigger margin. Thus we can add any nonnegative combination to the strict dates. The table was found by linear optimization. Only the integer checks enter the proof.
3. Each column adds one to g. The changes to \((T_1,V)\) are respectively \((0,0),(0,3),(2,0),(2,3)\). Each leaves C and the separate guide baseline unchanged. To obtain any interior pair of ratios, take a large total shift. Subtract the contribution of the initial dates from the desired durations and divide by that total. The resulting pair is still interior, so use its convex weights on the four corners.
4. The new crossings share the first passage through 135. Moving the first receipt there as in the [earlier study](PEER_GUIDE.md#which-durations-are-still-free) would now break a match. Instead increase the delay between 18 hearing 35 and 7 hearing 18, using the class on the first flight at (10, 17). This raises C alone among the four baselines. Moving the guide launch as before raises its baseline alone. With a large enough total shift both ratios to g first become arbitrarily small. Then raise each to any positive value. In particular at the lowest setting every \(B_{10,17}/g>22\) occurs.
5. On the first 1,238 releases only, omit the window trigger inequalities. The final column increases V while keeping g and \(T_1\) fixed. The [new crossings](PEER_RING.md) rule out this freedom using just the journals.

### How much is travel?

Even knowing a common transit time exists leaves **every ratio strictly between zero and one half** for transit divided by g. For necessity, the [earlier identity](PEER_CROSS.md) expresses \(7g\) as fourteen passages including handling. With positive handling each takes more than the common transit time.

For sufficiency, date receipts by \(k+\epsilon h\) and issues by the same value less \(t\), for any \(0<t<1\). Take \(0<7\epsilon<1-t\). At equal rank only like entries are compared and the heights strictly order them. Across ranks the remaining margin is positive. Repeatability holds since each passage fixes both heights. The height contributions cancel on each \(T_n\), so \(g=2\). This is a separate range for transit, without fixing the other ratios. Distinguishing handling from travel requires another measurement, for instance an independent local duration from receipt to issue.

## Replay

From this directory the first two commands use the archived journals. The last three execute the law and compare both service orders to the archives.

~~~sh
python -IBS peer_arc_read.py
python -IBS peer_arc_limits.py
python -IB peer_window.py
python -IB peer_arc.py
python -IB peer_arc.py --reroute
~~~
