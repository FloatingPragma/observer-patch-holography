# What the return sequence determines

**2a and 2b · Finite implication on a serial branch.** Call the interrogator 0 in the calculation. In the first experiment this role belongs to observer 1. Count its payments into a line of $d$ working relays. Each relay has one door back, one on to the next relay and one to a catcher. At the end both forward doors lead to catchers. Each starts with one resident, rotates through its three doors and issues once after each receipt. Catchers retain their arrivals. Finish one branch input before the next. There are no other inputs during the reading.

## One integer that a reader can recover

Set $Q_{-1}=0$, $Q_0=1$, $Q_j=3Q_{j-1}-Q_{j-2}$. The first positive-length denominators are 3, 8, 21 and 55. Give relay $i$ (numbered from 1) weight $w_i=Q_{d-i}$. Continue to the reader with $w_0=Q_d$ and give every catcher weight zero. At each relay the sum of the three neighbour weights is $3w_i$.

For a proof device, number the next three possible payments at a relay starting at zero. Let $b_i$ be the index of the back door and $c_i$ the index of the forward door. At the last relay either catcher can be designated forward. Form

$$
Z=\sum_{i=1}^{d}\big[(2-b_i)w_i-\mathbf{1}_{c_i>b_i} w_{i+1}\big].
$$

For the forward weight beyond the last relay use zero. A turn paying any neighbour of weight $v$ changes that relay's summand by $w_i-v$. This follows by moving the first of the three doors to the end of the list. The back-door case uses $w_{i-1}=3w_i-w_{i+1}$. Each summand is between zero and $2w_i-w_{i+1}=w_{i-1}-w_i$, inclusive. Hence $0\le Z<Q_d$.

The changes telescope along a payment route. An input from the reader adds $Q_{d-1}$, and a return subtracts $Q_d$. One input ends at a catcher or the reader. A route cannot circulate forever, since a relay visited infinitely often would pay a catcher. So with $p=Q_{d-1}$ and $q=Q_d$, the number of returns through question $n$ is exactly

$$
R_n=\left\lfloor\frac{pn+Z_0}{q}\right\rfloor .
$$

This holds even on transient starts. Successive injections visit every phase since consecutive denominators are coprime. The formula requires no reading of the initial doors. The reader intersects the intervals $q R_n-pn\le Z_0<q(R_n+1)-pn$, starting with $[0,q)$. The $q-1$ observations at $n=1,\ldots,q-1$ place the cuts at all $q-1$ internal integers. One fewer observation leaves two adjacent phases tied.

## How many answers distinguish three relays?

Successive slopes $p/q$ and $q/r$ with $r=3q-p$ satisfy $q^2-pr=1$ by induction. They increase strictly. If two slopes explain a prefix, every intermediate slope can explain it with some real phase fraction. Indeed the conditions $R_n\le n s+t<R_n+1$ on slope $s$ and phase fraction $t$ are convex. At denominator $q$ replace $t$ by $\lfloor qt\rfloor/q$ without changing any floor. Thus it suffices to exclude the two neighbouring lengths.

Two different adjacent slopes cannot share $q+r-1$ return decisions. In the common string indexed from zero, entries $i$ and $i+r$ agree for $i=0,\ldots,q-2$. Reduce indices modulo $q$ by the first period. Addition of $r$ on these residues forms a single cycle because $\gcd(q,r)=1$. All but one edge of this cycle still connect all the residues. The word would have to be constant, whereas $0<p<q$.

The bound is sharp. Choose phases $p$ and $q-1$ for denominators $q$ and $r$. Their cumulative counts are $\lfloor(n+1)p/q\rfloor$ and $\lceil(n+1)q/r\rceil-1$. They first disagree when an integer lies strictly between the scaled endpoints. A fraction $a/b$ strictly between the slopes satisfies

$$
b=q(bq-ar)+r(aq-bp)\ \ge\ q+r.
$$

Equality occurs at the mediant. For three versus four relays this gives **74 identical decisions and a split at 75**. For two versus three the split comes by decision 28. The 75-decision result identifies a three-relay branch against all finite positive lengths. A four-relay identification in this experiment uses the stated menu. Longer possibilities would require more data.

## From a phase to other clocks

Under the supplied cyclic orders the [predictor](predict.py) enumerates the 9, 27 and 81 possible starting rotations for the three allowed lengths. For each phase it requires identical future paths across **every** compatible rotation on questions 77–156. This finite step is needed because early paths can differ at equal phase. Each path fixes which relay receives from which payer. The rank difference of two arrivals at one relay then gives their credit difference if the forecast accounts for every intervening receipt. The [reader](audit_returns.py) tests those differences including returns from farther down the branch.

The orientation matters. Exchanging the two catcher names at the last relay preserves all return bits and exchanges their predicted hits. No duration in seconds or distance between observers follows from this calculation.

## A source between two quiet windows

One extra input entering at relay $j$ adds $w_j$ modulo $q$. This follows from the same telescoping sum even when that input returns to the reader. Let $Z$ and $Z'$ be the phases recovered from the first and last $q-1$ decisions of a local book. If their starting positions are $k$ outgoing questions apart, the observer computes

$$
S=Z'-Z-kp\pmod q .
$$

Only the two windows must be free of other inputs. Between them the reader counts every local issue towards its branch, including any caused by the source. A meeting of two unfinished inputs would require a separate argument. The mounted service follows one surplus to an exit before the next launch.

With the four-relay apparatus, let $x,y,z$ count extra inputs at 15, 30 and 47. At 1 the contributions are $8x+3y+z$ modulo 55. At 4 the same sum appears modulo 21. At 15 the instrument sees $3y+z$ modulo 8, and at 30 it sees $z$ modulo 3. Upstream work that the reader itself sends forward has already been counted in $k$. The first three moduli are pairwise coprime. Their readings determine the weighted sum modulo 9,240. Recovering a unique count requires an independent bound. Different source mixtures can agree even if the exact weighted sum is known.

## What survives ordinary service?

Take a path of three working stations with five distinct working neighbours outside it. One of the first station's exterior neighbours is observer 0. Start with at least two residents everywhere and run ordinary repair to clearance. From then on release grants outside the path only. Each working station ends with one resident each time. It issued at least once on the initial opening.

At each clearance, mark each relay's last issued door. A marked interior edge points to a relay whose last issue was later. A receipt must be followed by enough service to return to one resident. A cycle of last issues is therefore impossible. Of the 27 rotations, exactly three have a two-cycle on the first edge, and another three have one on the second. These sets are disjoint. The remaining 21 have distinct phases. To see surjectivity, consider the serial branch calculation on this same wiring with the outside acting as catchers. Start with any acyclic rotation. One injection preserves acyclicity because a new cycle would have to contain a changed last issue and hence a later one, all the way around. Repeating the injection visits every phase modulo 21. The reader also checks the bijection by enumeration.

Let $a_i$ count issues into relay $i$ from outside and let $R$ be the number of receipts at 0 from the first relay in a single clearance. Sum the local phase changes over all interior issues. Since receipt and issue counts balance at each relay, all interior terms cancel, even for simultaneous arrivals or traffic returning through the exterior. Thus

$$
Z'+21R=Z+8a_1+3a_2+a_3 .
$$

Knowing $Z$ gives both $R$ and $Z'$ by division. The two rotations at each relay now fix the shortest partial sequence of doors $P_i$ between them, of length $r_i$ from zero through two. Write $t_i$ for the remaining number of complete turns. Local balance gives

$$
3t_i-\sum_{j\sim i}t_j=a_i-r_i+\sum_{j\sim i}\mathbf{1}_{i\in P_j}.
$$

Only interior neighbours occur in these sums. In the indicator, $i$ denotes the destination. Multiply the right hand side by

$$
\frac1{21}\begin{pmatrix}8&3&1\\3&9&3\\1&3&8\end{pmatrix}
$$

to obtain $t$. The credit increments are $3t_i+r_i$. The middle exterior witness gets one payment per complete middle turn and one more if its door occurs in the middle partial sequence.

The [reader](unmounted.py) carries all 21 starting phases forward, retaining those consistent with each calibration report. For the later releases it propagates each surviving history separately, without checking intermediate answers. A count is determined when all surviving histories agree on it. Ties refer to this local test. Additional exterior information can rule out a continuation. Because the $a_i$ can include responses to the path itself, this is a reconstruction within a clearance.

## Predicting without that feedback

At the calibration cut, take the rotation inferred above for the three hidden stations. Elsewhere ask each station needed for its last issued door in the closed book. Given the wiring, the next door follows cyclically. The [advance forecast](before.py) follows each announced unit until collection before considering the next unit. Each step is legal because it moves an excess unit. This is a calculation of counts. The [actual experiment](acquire_future.py) admits a whole batch together and runs the native service with both traversal orders in separate replays.

Why do the counts agree? Start two legal clearances from the same resident counts and door positions, with all grants of one batch available. If one first exceeds the other's final issue count at a home, just before that issue the home has sent exactly the other total. Every neighbour has sent at most its other total, hence has paid this home at most as often, by cyclic order. The home thus holds at most its other final stock of one. This contradicts eligibility. Interchange the two clearances. Termination follows because a station issuing infinitely often would force infinitely many payments along a path to a collector with finite funding. The exit counts, local receipt increments and next rotations therefore agree through all the batches. This argument makes no assertion about within-batch dates, source labels or the order of the deliveries.
