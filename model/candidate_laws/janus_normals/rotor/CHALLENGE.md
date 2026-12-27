# Can a receiver recover a fact created after confirmation?

**Janus Normals · challenge control · 1, 2a and 2b.** Home 8 receives confirmation of its first page, then sends one new sign to home 0. Whenever the next question at 0 uses the incoming axis, its answer reveals the sign. On 80 homes even five different clock rates cannot explain the timing by immediate use with up to five pulses per batch, under the transport assumptions below. A wait at the receiver changes the answer. The final law remains open.

[Plan](CHALLENGE_PLAN.md) · [Control](challenge_kernel.py) · [Reader](challenge.py) · [Counts and digests](challenge.jsonl) · [Checks](test_challenge.py)

## What changes in the contact?

The [arrival experiment](ARRIVAL.md#what-if-the-questioner-can-use-the-product-immediately) has an ordering problem. Home 0 knows the product it sends to 8 **before** 8 records it. A detector at 0 could already have used it.

Here the author sends a fresh sign $z$ on the same question axis only after recording the confirmed first page. Both ends retain a local receipt. Call the incoming signed direction on the original page $v$, the receiver's first direction $p$ and its next two directions $r,t$. The receiver reads $zv$ in place of $v$ for the second comparison only. The final turn keeps the orientation $g=\operatorname{sign}(v\cdot p)$ from the original pair. All first tags are positive by the [declared preparation](positive.py).

**1 · Substrate.** The extra pulse travels on the existing return contact. The [author](../return_net.py) completes that send in its first action. The receiver already waits for that action before its second answer. Thus no new wait cycle or extra repair round is needed. The two endpoints check the transported question and sign. Given a free binary choice, equal probabilities maximize its conditional entropy. The choice to introduce a new sign and make it independent is supplied. This calculation neither derives that choice nor establishes a global entropy principle.

## What the two observers can check

**2a · Measurement.** Freeze the 11 and 60 directed contacts from the independent [arrival panels](arrival.jsonl). Hide each second answer. If its request is parallel or antiparallel to $v$, the ordinary comparison gives $r=zv$ with certainty. Home 8 and home 0 had **646** such trials. In 339 the new sign reversed the prediction. The table counts every link, including the ones outside complete circuits.

| Homes | First seed | Settlements | Challenges | On axis | Errors using $zv$ | Errors using $v$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 52000000 | 1024 | 11264 | 1934 | 0 | 946 |
| 80 | 52100000 | 4096 | 245760 | 40910 | 0 | 20364 |

Condition on the first pages and all second questions. The matched axes are fixed without the new signs. Any strategy that commits the answers blind to those independent fair signs has probability at most $2^{-K}$ of matching all $K$ on-axis answers. This statement concerns the preparation model. A reader with the private replay seed could predict every sign. The result establishes a usable dependence in this construction. It cannot certify physical randomness or exclude a shared tape.

Over **all** questions the second moment $I/3$ gives mean $1/3$ for $r\cdot(zv)$ and zero for $r\cdot v$. All 142 link intervals cover the respective means. Every corrected lower endpoint exceeds 0.175.

## Two readings around each circuit

**2b · Shared history.** Use the [five-home circuits and sine detector](LOOPS.md#read-the-two-phases-independently). Keep every circuit with consecutive first directions oblique, including the closing edge. Score $3g((zv)\times p)\cdot r/(4/5)$ early and $3g(r\times p)\cdot t/(4/5)$ late. Only the late reading skips $r$ parallel or antiparallel to $p$. The predictions are zero and $\sin(\pi/5)$.

| Homes | Circuits | Early count | Early mean and interval | Late count | Late mean and interval |
| ---: | ---: | ---: | --- | ---: | --- |
| 20 | 385 | 1925 | 0.0142 [−0.3043, 0.3326] | 1588 | 0.5594 [0.2088, 0.9100] |
| 80 | 19602 | 98010 | −0.0044 [−0.0490, 0.0403] | 81607 | 0.5836 [0.5346, 0.6325] |

The [plan](CHALLENGE_PLAN.md) covers 146 estimates together at 95 percent. For $n$ draws the half-width is $B\sqrt{2\log(5840)/n}$, with $B=1$ for directions and $3\sqrt5/2$ for phases. Condition on the inputs to each stage. The disjoint homes have independent fresh draws under the preparation model. The two stages can be dependent. Endpoints in the table round outwards.

## What can fit before sealing?

The following is a timing hypothesis for the measured comparisons. The [plan](CHALLENGE_PLAN.md) fixed the readings. The timing argument was developed afterwards.

* In a proposed common time coordinate, home $i$ begins its three replies at $b_i,b_i+a_i,b_i+2a_i$ and seals at $b_i+3a_i$. Each $a_i>0$ is free. The first mark is the **start of sending the pair**, before confirmation. Requests are booked in advance.
* A batch of up to $C$ signed pulses costs $\ell_{ij}=\ell_{ji}>0$ on this contact throughout the trial. Take the same positive integer capacity on the circuit. Stages run successively, with full packing where possible. Different contacts may work in parallel. This prices the pulses in the [actual exchange](../return_net.py), with [three pulses per relayed page](../../janus/law.py). Compression, overlapping stages and unequal prices would change the test.
* The first pair travels from $i$ to $j$, the product returns and the new sign goes out. This costs $F=\lceil 2/C\rceil+2$ batches. In the reverse direction the third pair from $j$ needs confirmation, then the two earlier pages. The new page is already present. This costs $R=\lceil 2/C\rceil+1+\lceil6/C\rceil$ batches.
* Use the [steady clock hypothesis](LOOPS.md#read-the-two-phases-independently). The late interval turns by a common $0<\alpha\le\pi/2$. Joint processing, including the fresh sign, occupies fraction $q_j\in[0,1]$ of the first interval, turning by $\alpha q_j$. The phase precedes the fresh detector draw. Let $W_j\ge0$ include all delays beyond the forward batch cost before that processing begins, including waiting for the local reference. Precomputing alternate answers and selecting one at readout would violate this model.

The turn at $j$ must end at its second mark. Home $i$ must have the complete return by its seal. Thus

$$
 b_i+F\ell_{ij}+W_j=b_j+(1-q_j)a_j,\qquad
 b_j+2a_j+R\ell_{ij}\le b_i+3a_i .
$$

Write $A=\sum a_j$ on one circuit and $D=1-\sum q_j a_j/A$. Sum each relation around the circuit to cancel the unknown origins. Then

$$
 D=\frac{F\sum\ell_{ij}+\sum W_j}{A}
 \le \frac{F}{R}+\frac{\sum W_j}{A}.
$$

## Can different rates rescue immediate use?

Average equally over selected circuits. Use the unrounded upper endpoint $U$ for the early sine and lower endpoint $L$ for the late sine. By concavity $\sin(q_j\alpha)\ge q_j\sin\alpha$. The unweighted mean of the fractions therefore obeys $\bar q\le U/L$. On 80 homes this is below 0.07528. Equal intervals within each circuit give $\bar D>0.924$. Allowing arbitrary weights at first gives only $\bar D\ge1-5\bar q>0.623$.

The return deadline limits those weights. Add the forward and reverse relations **on the same link**. Even dropping all positive travel and waiting costs gives

$$
 3a_i\ge (1+q_j)a_j .
$$

Follow the four distinct predecessors of $j$, using the factor $1+q_j$ on the first step and 1 thereafter. This gives

$$
 A\ge a_j\left[1+(1+q_j)(1/3+1/9+1/27+1/81)\right]
   =a_j(121+40q_j)/81.
$$

Consequently $q_j a_j/A\le81q_j/(121+40q_j)$. The right side increases and is concave. Average over homes and circuits and apply Jensen's inequality to obtain

$$
 1-\bar D\le\frac{405\bar q}{121+40\bar q}
 \le\frac{405U}{121L+40U}<0.246 .
$$

The 20-home panel gives no useful lower bound here. On 80 homes the result rules out $W_j=0$ everywhere for each of the first three rows, **even with different rates and origins**. The last column bounds the mean of $\sum W_j/A$ from below, with the same simultaneous coverage.

| Capacity $C$ | Forward $F$ | Reverse $R$ | $F/R$ | Minimum mean wait fraction |
| --- | ---: | ---: | ---: | ---: |
| 1 | 4 | 9 | 4/9 | 0.309 |
| 2 | 3 | 5 | 3/5 | 0.154 |
| 3 to 5 | 3 | 4 | 3/4 | 0.004 |
| 6 or more | 3 | 3 | 1 | 0 |

These are restrictions on explanations of the detector readings. They do not measure a channel capacity or a speed.

## When would the five clocks agree?

Consider the exact zero early mean, a stronger premise than the finite intervals. Since each sine is nonnegative, every $q_j=0$ almost surely. With no wait, $D=1$ forces $F=R=3$. The two relations give $2b_j+3a_j\le2b_i+3a_i$. Closing the circuit forces equality on every edge. Thus the midpoints between first reply and seal agree.

Add one more requirement. Each sender must finish delivering its challenge before starting its next reply. Then $b_j+a_j=b_i+3\ell_{ij}\le b_i+a_i$. All second marks agree around the circuit too. Subtracting twice the common second mark from the common doubled midpoint gives one $a$. The origins then agree and $\ell_{ij}=a/3$. These conclusions concern one circuit. They do not synchronize different circuits.

For example, set all $b_i=0$, $a_i=3$, $\ell_{ij}=1$ and $C=6$. The pair, confirmation and new sign finish at 1, 2 and 3. The second exchange relays one earlier page by 6. The third relays two by 9, at the seal. Alternatively set $a_i=9$, $C=1$ and keep the same origins and batch costs. The challenge arrives at 4 and waits five units. The middle exchange takes six units and the third takes nine. Both accounts permit the same comparison at each mark. These examples assign times to the reply exchanges through sealing. They leave the later collection untimed.

Even a fresh unpredictable challenge does not remove this ambiguity. In any feasible account with unrestricted buffering, shorten every transmission by the same factor in $(0,1)$, then hold each arrival until its original release to the local apparatus. In order of local dependencies, each comparison receives exactly the same inputs and produces the same output for the same draws. This works for every sign choice. A measurement **before** the hold, or a separately established rule limiting it, is needed to infer transit. No independent proper time, geometry or particle mass has been measured.

The [early request experiment](REQUEST.md) removes the extra pulse and the separate receipt. It tests the timing bound on fresh openings.

## Replay

The [pinned Collider](../RESULTS.md#replay) runs a temporary variant. The [independent settlement](measure.py) checks the page books and journal digest on every opening, varying the enabled order by the seed modulo three. Collectors 0 and the highest address compare the books. Only the contact endpoints use the extra sign. The replay compares both receipts separately. The seed and author key the simulation draw. Neither is an input to the detector.

Each line of the [record](challenge.jsonl) gives the full panel digest including receipts, circuit counts and phase histograms as in the [original experiment](LOOPS.md#replay). For each link it stores raw and corrected counts in the [direction bins](EARLY.md#replay).

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.challenge" "$OPH_REPLAY_KERNEL" | diff "$d/challenge.jsonl" -
python -B -m "$m.challenge"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_challenge.py"
~~~
