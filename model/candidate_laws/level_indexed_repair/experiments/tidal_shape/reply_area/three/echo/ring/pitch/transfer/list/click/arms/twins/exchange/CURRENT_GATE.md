# Two path currents predict one report

**2a and 2b · Bounded Level 202, seed 1486.** When the probe is active, two disjoint sets of links each contribute a signed count of magnitude one. Their signs agree or cancel. Observer 19 records an extra count exactly on cancellation. A squared circulation sampled at the probes passes a discrete positive transfer test with one specified distribution of choices. The part that changes between probes comes from those choices.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=current-gate) · [Two sponsor readings](TWO_READINGS.md) · [Check](current_gate.py) · [Three probes](THREE_PROBES.md) · [Uneven and staggered probes](PREDICTION.md) · [Counting signed currents](CONTINUING.md)

## Read the currents before looking at 19

Use the [earlier definition](CONTINUING.md#two-readings-from-the-same-payments) of $J_h(k)$, the change in signed circulation between two consecutive sponsor payments at a relay. Count each issue in the new part of the signed past once. For this comparison the observers pool the eight signed books. Inclusion in a contact past does not imply delivery of every contributor's private book.

Add $4s$ to every sponsor index below. Read $X=J_8(72)^2$ before either probe purchase. Its last contributing cut at 8 already lies in the past of receipt $113+6s$ or $114+6s$ at 23. The earlier gap $g$ independently recorded by 10 gives $X=2(3-g)$.

At 23 take $k=77+(4n-1)i$ for probe $i=0,1,2$. Partition the active ring links at 21 and 23.

* $A$ counts issues on $21\to38\to23$ minus issues in the reverse direction.
* $B$ counts issues on $23\to10\to3\to8\to21$ minus issues in the reverse direction.

Each path sum includes all issues on its links. Each issue need only traverse one link. Compute $Q=(A+B)^2=J_{23}(k)^2$. On return $K=42+2s+2ni$ at 19, subtract $K-2$ from the report of 40 to obtain $z$. The last intake of the comparison at 23 already lies in the recorded past of return $K-1$.

| Choice | Earlier $X$ | $A$ | $B$ | Gross issues on the two paths | $Q$ | Report excess $z$ |
|---|---:|---:|---:|---|---:|---:|
| Blank | 0 or 4 | 1 | 0 | 3 and 10 | 1 | 0 |
| Read | 4 | 1 | −1 | 3 and 9 | 0 | 1 |
| Read | 0 | 1 | +1 | 3 and 5 | 4 | 0 |

Thus **$X+Q=4$ on a read**, and $z$ is one exactly when $Q=0$. Reversing the ring changes both signs together, so the forecast survives. The two signed squares stay fixed on the active rows. The gross traffic changes. The partition and the sampling index came from inspecting this opening.

A balanced two-mode description of the active rows uses $(A,B)/\sqrt{2}$ and the difference projector, giving probability $(A-B)^2/4$ of the extra report. The blank is a changed operation. Feeding $(1,0)$ directly to the same projector would predict one half, whereas 19 always reads zero. A probability law for an independent measurement of the separate modes remains to be established. The calculation here uses measured signed counts.

## Domains and a failing control

This retrospective comparison holds at all 1,344 probes of the [448 regular runs](THREE_PROBES.md) and 384 probes of the [128 uneven runs](PREDICTION.md), using the respective offsets $(0,7,30)$ at 23 and $(0,4,16)$ at 19 in the latter. It also holds on the first probe of the 128 staggered runs, for **1,856 comparisons**. For the latter runs continue the same test at offsets 21 and 34 at 23 and 12 and 18 at 19. The predicted square fails 128 times at the second probe and 64 times at the third. Reading the extra report as cancellation fails 64 times at the second and never at the third. The timing of the purchases matters.

## A positive transfer and a conditional forecast

Sample the square **once per probe**, keeping the interval $4n-1$ in sponsor counts fixed within a run. Use the first 384 regular runs. Within each of 48 panels hold shift, priority, spacing, route and command fixed. Weight the eight three-choice words equally. These weights are a laboratory input.

At fixed $X$ both of the first two readings are fair on $\{1,4-X\}$, and each pair occurs twice. Let $f=1[Q=1]-1/2$. Suppose a stationary reversible Markov account with a positive self-adjoint transfer $T$ gives this instantaneous reading, possibly on a larger space. Then

$$
0=E[f_0 f_1]=\langle f,Tf\rangle=\|T^{1/2}f\|^2.
$$

Hence $Tf=0$. The conditional probability of the blank at the next position is exactly one half even given the full current Markov state. In particular the third reading must be fair conditional on each pair. **All 192 conditional comparisons agree.** This tests a consequence of the first two readings on archived data. The third was withheld in the calculation only.

The complete triples at fixed $X$ are stationary and invariant under reversal. A positive transfer realizing them keeps $X$ and draws a fresh fair choice at each position. It averages over that choice and is an orthogonal projection. This also works under any mixture over $X$. For the fluctuating part the conditional covariance at lags zero, one and two is $((3-X)^2/4,0,0)$. In a mixture the remaining positive-lag covariance is static. A continuous transfer $e^{-\tau H}$ with ordinary finite energies cannot kill a nonzero vector exactly at a positive lag. There is **no measured finite decay energy** in this term. The [four-cycle oscillation](CONTINUING.md#how-far-from-a-positive-transfer) on individual sponsor increments remains visible at finer sampling.

**A test beyond two-point correlations.** Keep just the four words with an even number of reads at equal weights. Every one- and two-position distribution and time reversal still agree. Write $S_i=+1$ on a blank, $-1$ on a read. Reflect across the middle probe. For a reversible Markov transfer the expectation

$$
E[S_0\,1[S_1=-1]\,S_2]
$$

is nonnegative by conditioning on the middle state, since the conditional means on the two sides coincide and their product is a square. The eight-word panel gives zero. The four-word control gives **$-1/2$**. No frequency or energy conversion can repair this difference in joint probabilities.

Run `python3 -IBS current_gate.py` here. The check uses the existing signed archives for [regular trials](three_probes.json.gz), [additional schedules](three_clocks.json.gz) and [uneven and staggered pulses](uneven.json.gz).
