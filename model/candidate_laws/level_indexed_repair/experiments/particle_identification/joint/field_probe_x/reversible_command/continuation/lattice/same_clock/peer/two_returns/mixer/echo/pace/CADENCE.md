# Can two readers use the same mark as a simultaneous tick?

**2a and 2b · Level-indexed repair v0.1.** On [P's extra turns](../../../orbit/source/turn/README.md), two receivers X and Y can be assigned the same number by the transferred clock. In one case both get mark 253. Yet if deliveries from each relay to its two recipients take equal times, **Y must receive that mark first**. The order follows from four local gaps. An observer can recover a shared count without recovering simultaneity. The final law remains open.

## Predict the numbers

This is a follow-up on two existing archives. After reading the preparation we fixed the mark prediction before scoring the books. The timing witnesses below were selected afterwards. These are bounded Level 202 preparations on the same [two placements](README.md). P can make eight extra triples of issues. Each pays F, S and H once. The control leaves those triples out. The balanced archive evens the grants after 128 ordinary turns. The [reader](cadence.py) checks the decompressed digests of both archives. The apparatus and the identification of the contacts are supplied.

For each ordinary index q, count P's deposits at F before the qth D deposit. Add one if D comes first on this placement. Call the result $N_q$. In the control it equals q. On active copies it steps by two instead of one at 33, 45, 57, 69, 81, 93, 105 and 117. F can find these steps from the two incoming doors alone.

* For a payment from F to Y, take q to be the D count at issue.
* For a payment from S to X, take the P count n at issue. Use the group q with $N_{q-1}<n\le N_q$. This uses the comparison with F.
* Predict the H mark from the [ordinary FS calibration](README.md) at q, adding $N_{q-1}-(q-1)$. The extra payment in group q has yet to affect the close at H that supplies this group's mark. It enters the next one.

For $29\le q\le128$ this predicts all **2,480 X marks and 4,896 Y marks**. On the 3,784 active readings, omitting the correction misses 3,592. H's own intake agrees at all 6,400 checked closes. The two registrations are separate copies with the same unmarked books. Repeated readings across the 64 preparations are exact checks on these records. They give no estimate of success on other preparations.

## The four gaps

Take the second placement, active VS1 in the original archive. X 1728330 at receipt 48 and Y 1727670 at receipt 91 both read 253 in their respective registrations. Both date to group 117. Match each payment in the common unmarked books by sender, door and ordinal. The following numbers count local operations from one.

| Observer | Earlier | Later |
|---|---|---|
| F 1727667 | 545 pays Y | 546 pays P |
| P 1728332 | 628 receives F's payment | 629 receives S's payment |
| S 1728335 | 281 pays P | 283 pays X |

In any additive time description in common units, let W be the sum of those three local durations. It includes four positive gaps. Write $d_{UV}$ for the travel time of the indicated payment from U to V. Substitution gives

$$
t_X-t_Y=W+(d_{FP}-d_{FY})+(d_{SX}-d_{SP}).
$$

Thus equality within each pair of flights forces $t_X>t_Y$. So does a bound on the absolute sum of flight differences smaller than W. Synchronizing the marks would require a travel imbalance of exactly $-W$. The test uses no steady launch assumption. It predicts order in either copy given the flight comparison. Inferring a time difference across copies would also require a common time assignment for their matching events.

## Can both streams arrive steadily?

Even granting each its own rate, the active answer is no. Let l be 1 where P arrives first and 2 where D arrives first. For $l\le i\le128$, the ith D receipt lies strictly between P receipts $k_i=N_i+1-l$ and $k_i+1$. Two steady arrival streams would require $k_i<ai+c<k_i+1$ for some positive a in P periods.

For the residual $ai+c-k_i$ put $b=a-1$. Its value at 32 exceeds its values at l and 117 by $(32-l)b$ and $8-85b$ respectively. The maximum of these two differences is least at $b=8/(117-l)$. The reader checks all the brackets at this slope. The minimum spread is exactly $62/29$ and $48/23$ on the two placements respectively. Both exceed one. Even widening each side by e requires $e>33/58$ and $e>25/46$ respectively. These are sharp infima for the brackets alone. The passive brackets allow a unit slope. The test does not determine which source or journey changed.

**A check at the source.** Between each consecutive pair of D arrivals through 128, F makes one uninterrupted burst of issues. Over the corresponding intervals between H receipts at P, P pays F twice in the eight affected intervals on each active copy and once otherwise. This accounts for all 8,128 intervals, including 256 doubles. The extra launches are present in P's own record. Counting P instead as the steady clock would put the change on D, F and H together. These counts do not measure durations.

## What if only the ordinary launches are steady?

Give P's ordinary launches to F period one from 1 through 128. Between launches q−1 and q put each extra launch at phase B after q−1. Use period one also for D's launches to F, H's closes 28 through 127 and the decoded groups at both receivers over the tested interval. Each observer has a separate origin. Require strict local order and one positive flight d for every payment.

The exact region on the active preparations is

$$
0<2d<B<1.
$$

On every active copy F pays P after receiving an ordinary launch and the reply reaches P before an extra launch in that interval, for at least one such extra. This forces $2d<B$. The extra launch precedes the next ordinary one.

For sufficiency use the following dates, with the period T of each row. Ordinary P launches are at $qT$. At D add the given offset with sign + where P arrives first and − elsewhere. Use the H offset at each close and the X and Y offsets at each decoded group. An extra is at $(q-1)T+B$ before normalization.

| T | d | B | D | H | X | Y | Order |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 0 | 0 | 0 | 0 | 0 | 0 | ties allowed |
| 1 | 0 | 1 | 0 | 0 | 1 | 1 | ties allowed |
| 2 | 1 | 2 | 0 | 1 | 2 | 2 | ties allowed |
| 100 | 25 | 75 | ±3 | 26 | 65 | 60 | strict |

Run `python -IBS cadence.py` here. It checks all four assignments through settlement on **1,238,616 matched deliveries**, including the controls with no extra launches. Divide each row by T. The first three points are the triangle's vertices. Every interior point is a weighted average with positive weight on the last row. Mixing the dates of every event preserves the common travel constraint and gives every local gap positive duration.

An independent determination of B would now bound d. Taking B to be one half just because there are two payments in a group would supply the missing calibration by hand. The paired records leave all $0<d<1/2$ possible when B is free. Neither physical proper time nor an absolute distance follows.
