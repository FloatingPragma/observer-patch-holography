# Which comparisons would give a shared interval?

**Janus v1 · 2b.** A neighbour's second message could arrive at the same interval from its first as the next neighbour's pair. A receiver could test this before merging them. On the [reconstructed contacts](README.md) ten such receivers on 20 homes, or forty on 80, suffice under fixed link delays. The merged journals omit that reading. The final law remains open.

[Timing models](clock.py) · [Listener sets](panel.py) · [Checks and counterexamples](test_transit.py)

## What changes if a receiver waits?

Label the seal as collection zero at each home. The copy rule waits for the preceding collections of all three neighbours. To compare possible durations, assign completion labels $T_i(r)$ to those events. Write $c_{ji}>0$ for the time from completion at $j$ until its message is available at $i$. Use the same units for this comparison and allow different delays in opposite directions. A label in this construction is a hypothesis about readings. It is never a scheduler index.

First suppose each home closes on its **last** required arrival, with fixed delays and strictly increasing completion labels. On both tested charts all logs have the same length, so no shorter log runs out during growth. Then

$$
 T_i(r+1)=\max_{j\sim i}\{T_j(r)+c_{ji}\}.
$$

Start all labels at zero in two examples. If every delay is one, all intervals are one. Increase only the delay from 78 to 79 to two. Home 79 then has labels $0,2,3,5,\ldots$ and 78 has $0,1,3,4,\ldots$. The [check](clock.py) verifies the same added seals at every home. The same example works at 18 and 19 on 20 homes. Every sign in the [two-channel experiment](README.md) is unchanged. No analysis of those sums alone can select the interval.

## A sharp test using the first two intakes

At listener $i$, record when each neighbour's seal and first collection become available, before the two merges. Write those local arrival marks as $A_{ji}(0),A_{ji}(1)$. Local offsets cancel. For two neighbours $j,k$, compare

$$
 [A_{ji}(1)-A_{ki}(1)]-[A_{ji}(0)-A_{ki}(0)] .
$$

Write $a_j=T_j(1)-T_j(0)$. The comparison is $a_j-a_k$ because $A_{ji}(r)=T_j(r)+c_{ji}$. A fixed positive gain of the listening instrument preserves a zero. To combine nonzero tolerances the gains need calibration. A drifting instrument or a change in link delay can imitate a change at the sender.

Join each pair of senders compared by a listener. Suppose these links connect all homes and every absolute comparison is bounded by $\epsilon$ in common units. Along a shortest chain the errors add. Thus the spread of the $a_j$ is at most $D\epsilon$, where $D$ is the longest shortest chain in this comparison graph.

This bound holds for **all** subsequent intervals too. If every increment lies between $m$ and $M$, every term in the next maximum increases by between $m$ and $M$. So does the maximum. Induction keeps all intervals in the original range. Zero error gives a single interval up to scale, with no synchronization of the starting labels required.

| Homes | Listeners | $D$ for the listed set | $D$ using every home |
| ---: | ---: | ---: | ---: |
| 20 | 10 | 5 | 3 |
| 80 | 40 | 13 | 6 |

The [two sets](panel.py) minimize the number of listeners for this test. Each listener joins at most three components into one. Starting from $n$ separate homes requires at least $\lceil(n-1)/2\rceil$ listeners. Both sets meet that bound. The diameter need not be minimal.

**Why connectivity is necessary.** If the sender graph is disconnected, assign a value $a_i$ of one on one component and two on the others. Set every initial label to zero and every incoming delay at $i$ to $a_i$. The first intervals are precisely those values. Every monitored comparison vanishes. All completion sequences increase by the maximum argument. The [test](test_transit.py) constructs this rival for each individual omission from each listed set.

**Why the error bound is sharp.** Take $a_i=1+\epsilon d_i$ for nonnegative $\epsilon$, where $d_i$ is distance from an endpoint of a longest shortest chain in the sender graph. Use the same construction. Each monitored difference is at most $\epsilon$ and the spread of first intervals is $D\epsilon$.

These are implications for the proposed instrument. Neither the times before merging nor stationarity of the links follows from the journals. A shared interval in this model would calibrate closures. An independent physical clock, free motion and a measured return need their own comparisons.

## What if a record could travel as soon as it arrives?

Consider instead a **first** arrival model. It makes a stronger prediction. Let each origin $s$ launch its own seal at an arbitrary label $b_s$. Suppose each home forwards immediately on fixed positive directed links. For each receiver $i$, group the true first arrival times by the recorded bin $r=d(i,s)$ from the [inferred chart](results.jsonl). Suppose the times in each bin lie between its earliest time $F_i(r)$ and $F_i(r)+W$. At every home the first three bins must be in order with the gap from the latest time in one to the earliest in the next greater than $W$. Require every later bin to follow these three in order. These are extra timing premises.

For $W=0$ every directed delay must take the form

$$
 c_{ji}=\tau+b_i-b_j,\qquad \tau>0 .
$$

All closed routes then cost their number of contacts times $\tau$. The launch offsets need no common zero. Reciprocity is unnecessary. For positive $W$ the corrected costs $c_{ji}+b_j-b_i$ all lie in $[\tau,\tau+(3D+1)W]$, using the diameter for all listeners. The spread bound is $10W$ or $19W$ on the tested charts.

**Proof.** Each home has three neighbours and six distinct homes two steps away. The [check](clock.py) verifies this from the recovered routes. A neighbour $j$ reaches $i$ directly. Any other last relay $k$ first has to hear $j$. Its own direct transmission reaches $i$ no earlier than the first bin of neighbours. Forwarding $j$ costs more than $W$ extra, so it misses that bin.

Take a source $s$ two contacts from $i$ with unique middle $j$. Any other last relay $k$ is at least two contacts from $s$. Pick a neighbour of $k$ other than $i$. Its seal is in bin two at $i$, and reaches $k$ more than $W$ before $s$ does. Sending both through $k$ therefore puts $s$ too late for bin two at $i$. Thus $s$ must travel through $j$. Its first arrival and that of $j$ have the same last delay.

Put $a_j=F_j(1)-b_j$ and $u_i=F_i(2)-F_i(1)$. Subtract the two arrivals at $i$. Their difference is the difference of the corresponding arrivals at $j$. Each arrival exceeds its own bin minimum by between zero and $W$, with no excess for the local seal. Hence

$$
 -W \le u_i-a_j \le 2W .
$$

Two neighbours of $i$ therefore differ in $a$ by at most $3W$. The same sender graph links every pair by at most $D$ comparisons. Put $\tau=\min_j a_j$. The corrected cost into $i$ is $a_i$ plus at most $W$, as claimed. Along any path the launch offsets telescope. Conversely at zero width any positive delays of the given form reproduce the recorded bins under immediate forwarding.

A collection label does not measure $W$. Identical labels at the end of a merge give no bound on the spread of arrivals before it. This is the distinction between the two models that a reader must test.
