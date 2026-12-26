# Can separate choices of frame at both ends absorb every turn?

New bookings of [driven alternating Janus Balance](DRIVEN.md). Janus is the reference candidate and the final law is unknown. A [comparison within one home](SAME.md) excluded a common reading with identical arrivals under its assumptions. Give the rival a different frame at each **sending** home as well as a separate frame at every **receiving** home. Even the same address may have two different frames. This tests a finite premise of OPH-07. It assumes no physical distance or curvature.

## 1 · Substrate

Use 2,048 new full 20-home releases per arm in eight consecutive batches of 256. Begin at 23,900,000 for the turn arm and 23,910,000 for the settings control. Use the seed modulo three for the order. Recheck the first seed per batch under all orders. Verify the complete active words, the deliveries and loop updates.

Use only the three opening pair comparisons at each home to determine the reciprocal signs $z$ on edges. Enumerate all simple cycles of length eight in the 20-home contact graph. Keep those with negative sign product. Each has two alternating lifts between sending and receiving copies of the graph. Use both. Thus each directed edge gets weight $n$ equal to the number of retained undirected cycles containing it. These choices must not use the remaining common flip, the opening product or the subsequent question and answer.

## 2a · Measurement

Write $T$ for the component of the forward weak map $L u_1$ transverse to $M$, $r=|T|$ and $C=r^2/6$. On each directed opening at $h$ to $j$, the continuation at $j$ is either weak or sharp. Score zero if weak. If sharp, use the actual requested port $q$ and fresh product $w$. Score $z_{hj}(u_q\cdot T) w$. Average with the weights above, dividing by $C$.

Predict 1 with the turn and the weighted mean of $z$ without. The rival can assign arbitrary unit vectors to all sender and receiver frames after seeing all opening pair comparisons and before seeing the remaining independent draws. Its normalized conditional edge mean before sign alignment must be the scalar product of the two assigned vectors. Require the conditional ticket structure and calibrated second moment in the test. Its weighted expectation is at most $\cos(\pi/8)$.

## 2b · Shared comparison

For both arms use two-sided conditional Bernstein radii with $t=\log(80)$, variance bound $V=C(1+2C)\sum n^2$ and absolute centred block bound $B=(r+C)\max_h\sum_j n_{hj}$, taking one sender per booking as a block. Use radius

$$
\frac{Bt/3+\sqrt{(Bt/3)^2+2Vt}}{C\sum n}.
$$

Require nonzero total weight, both predictions inside their intervals and the turn lower endpoint above the rival ceiling. Audit both lifts, the relation between the native signs and the transverse expectation, and the block bounds. A calibration that varies separately per directed contact can still agree exactly. Do not equate rejecting frames with identifying a physical gauge field or gravity.
