# The remaining 22 comparisons are strict

Use the notation of the [full records](RECORDS.md). In every entry of the last column, put

$$
r=\left\lfloor\frac d{i-d}\right\rfloor,\qquad v=c_r,\qquad l=v/g.
$$

The table gives $d<i$, $r\in\{2,3\}$, $l\in\{2,3\}$, $D-i>d(l-1)$ and $d-18<r(i-d)$. The first i bits have probability at most v. We show that no device can attain g on the full word. Since finite-word probabilities are continuous on a compact set of rules and initial distributions, the upper bound on the optimum is strict.

## What a bounded wait costs

Call a state bounded if the lengths of its possible all-zero walks have a finite upper bound. If a first tick must occur by some finite deadline and can occur at use 18, there must be at least 18 bounded states. Indeed along a successful walk of 17 zeros before the tick, each state before an output is bounded since it was reached along zeros from the given preparation. They are distinct since a repeated state would give a repeatable zero cycle. The argument permits an initial mixture.

Suppose the device has at least 18 bounded states. On the [single-tick calculation](README.md) for use i the path of last departures can still have up to d states. But every nonempty closed zero walk uses only unbounded states. Thus in the trace estimate the dimension can be reduced to $d-18$, while the required excess is still at least $i-d$. This gives at most

$$
c_{\max(1,\lfloor(d-18)/(i-d)\rfloor)}<v.
$$

To handle zeros in the matrices, multiply the matrix Q of transitions emitting 0 by $1-\epsilon$ and transfer the removed row mass to ticks. This preserves all possible zero walks and ensures strict row deficits. Only positive-weight paths enter the last-departure argument and every relevant return series still converges. In the trace inequality, use just the possible roots of closed walks and pad by zeros to $d-18$. In the cycle argument, no simple cycle uses any of the bounded states. Thus the same reduced dimension applies there as well. Pass to the limit on the finite tick event.

## Filling a state to capacity

Suppose a rule attains probability at least g on the full record. Each suffix from offset i through offset $D-1$ has maximum probability at least $g/v=1/l$. For any offset t with maximum $1/l$, the prefix of length t must have probability v. Indeed its upper bound is v and the full success is at least $v/l$. Consequently the first tick at i has probability v and every later output through t is certain given this event. Moreover all states reached with positive probability after that prefix must attain the suffix maximum, by equality in the conditional average.

It follows that $t<i+19$. Otherwise the 1 at position $i+1$ and the next 18-use wait ending in 1 would be certain after success at i, forcing 18 bounded states and contradicting the first-tick probability v.

At each such t with $i<t<i+19$, choose a maximizing state that is unbounded. This is possible because if all states reached at t were bounded, then from just after the 1 at $i+1$ the next tick would have a finite deadline. The intervening zeros through t are certain, and the finitely many states reached there have bounded remaining waits. Yet a tick at use 18 from this start has positive probability by full success. Again this would force 18 bounded states. For every other offset, including i, choose any maximizing state.

Since $D-i>d(l-1)$, some state must receive at least l suffixes. Incompatibility forces exactly l, each of probability $1/l$. All their offsets lie in $[i,i+19)$ and at least one exceeds i since $l\ge2$. Thus this state is unbounded. But every assigned suffix requires a 1 within 18 uses and their probabilities sum to one. An all-zero walk of length 18 with positive probability is impossible, a contradiction.
