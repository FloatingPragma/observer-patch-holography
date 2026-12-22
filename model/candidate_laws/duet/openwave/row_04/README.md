# OW-04 · Can observers identify a freely moving excitation again?

**Locally demonstrated on Duet's 20-home sphere.** A signed load
deviation can move indefinitely under the ordinary lottery. Its hand
has a label that two groups can recover from their own clock readings
after release. The same detector distinguishes a change of label while
the load keeps travelling.

| Opening | What the observers can establish |
| --- | --- |
| [One double, all others single](MOBILE.md) | The sign reaches every home infinitely often almost surely. Even and odd receivers excluding the source both recover D and T. In the two runs the sign moved 59 and 89 times. The model bounds a wrong panel decision by 0.001. |
| [One vacancy and one double](CONFINED.md) | At fixed reserve two steps of separation permit cancellation almost surely. At five steps both signs survive and each revisits all three neighbours. |
| [Two doubles, one vacancy](SURVIVOR.md) | All homes match 40 transfers after a cancellation enters the route's history. The excess survives. Assignment of names through earlier equal encounters depends on the rule. |

The [phase comparison](../TRANSPORT_CLOCK.md) reads a prepared phase
within T on short routes. The survival theorem concerns membership in
D or T. It makes no promise that every phase survives. The earlier
reserve experiment below addresses a distinct excitation.

**Expected OpenWave credit ⚠️.** This is a forecast for the signed
excitation. The choice of preparation and the rule that carries the
hand require scrutiny. See the [criterion and choice record](DESIGN.md).
Interval Echo remains the official OPH entry.

## Earlier test with a single half of reserve

**Demonstrated for one mobile clock disturbance on the settled 20-home sphere.**
Observer 0 releases a pulse. The observers follow it through 103 payments,
including a visit to 19 and a return to 0. On every free continuation there
is exactly one holder. On any load question touching that holder, its
clock alone has reduced readiness. Two neighbours can distinguish the response
from empty and from a fixed clock bias in repeated tests at arbitrarily late
visits, even with the payment records hidden.

**Reserve pulse alone 🚧.** The smallest permitted surplus cannot
split. Diffusion of a conserved reserve explains all these readings.
The [criterion and choice ledger](DESIGN.md) explain the local scope.
There is no identification with an electron, a coherent bound state or an
excitation moving in a measured 3D space. Interval Echo remains the official
OPH entry.

## What the observers compare

**2a · Clock measurement.** All homes have one load, zero electric record,
the minimum reserve and a hand in the upper doublet. In the pulse preparation
0 has one extra half-unit. In the empty preparation it has none. After release
all [Duet proposals](../../SPEC.md) remain active with fresh independent
choices. Each home logs one tick on ready and retains the wait answers too.

The [pulse record](pulse.json) comes from a simulation with seed 2026122050.
There are 27,149 comparisons. At tick 18 observer 0 pays 6, who receives
at its own tick 26. At the 97th transfer observer 19 receives at tick 3510.
It pays 5 at tick 3538. Six transfers after arrival at 19, observer 0 receives
again at tick 3633. The pulse visits all 20 homes. These readings do not
supply a common flight time.

On a load question, a separate operation from a transfer, which endpoint
alone answers ready? The holder has predicted probability $q$ of ready and
the other has $p$. Conditional on disagreement the other alone should be
ready with probability $p(1-q)/(p+q-2pq)=0.7011$.

| Load questions | Both ready | Both wait | Other only | Holder only |
| --- | ---: | ---: | ---: | ---: |
| All 1,813 touching the holder | 1,663 | 3 | 108 | 39 |
| Outward | 1,588 | 3 | 101 | 37 |
| Return | 75 | 0 | 7 | 2 |
| Omitting both 0 and 19 | 1,410 | 3 | 93 | 35 |

On the other 15,929 questions, 395 favour the lower numbered home and
375 the higher. The [reader](pulse.py) also allows each edge its own fixed
endpoint biases. Among disagreements on each edge, condition on the number
of holds and sole successes by the lower home. Under independent fixed
biases their overlap is hypergeometric. Convolving the 17 informative edges
and including the fixed contributions from the others
gives an expectation of 84.75 other-only answers and a one-sided tail of
$1.51\times10^{-6}$ for 108 or more. The return alone has no informative
edge and its equal-rate tail is 0.090. These are retrospective checks on
simulated draws. Load answers in this sector cannot steer the route or
the return stopping rule.

## Why an arbitrarily late test works

**1 · What can change.** Equal loads stay equal. Zero electric records
leave every face stable. A reserve payment moves exactly one half above
the minimum to its neighbour. Induction leaves one holder after every
operation, including refused offers. The [port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py)
are block diagonal. The readiness filters are scalar on the upper doublet.
All doublet preparations, either turn sign, rotations within that doublet
and arbitrary initial holder positions therefore give the same two rates

$$
p=e^{-(3-\gamma)/16}=0.976410,\qquad
q=p e^{-1/32}=0.946369,\qquad \gamma=(3+\sqrt5)/2 .
$$

**2a · The late test.** Choose any home, for example 19. Wait through
$N+1$ of its own ready ticks for any finite $N$. Read the answer to its
256th subsequent load question, counting waits. Continue past any return
to 0. All these visits occur almost surely since each conditional chance
of a tick or of an incident load question is bounded below. The test uses
no knowledge of the current holder.

Write $L$ for the contact graph Laplacian. A given directed move from the
holder has probability $m=0.10pq/60$ per proposal. The observer's next
load question has hazard $h=0.65(3/30)$. Those events are disjoint.
Starting at the observer's stopping visit, the kernel to the next question
satisfies the first-step equation

$$
K=hI+[(1-h)I-mL]K,\qquad K=(I+(pq/39)L)^{-1}.
$$

The same equation applies between questions because a load answer leaves
the holder in place. The [certificate](persistence.py) checks positive
pivots for $L+\mathbf1\mathbf1^T/20-3I/4$ in exact rational arithmetic.
The smallest pivot is $765/8672$. Hence every nonconstant eigenvalue of
$L$ exceeds $3/4$. The exponential inequalities $e^{-x}>1-x$ and
$1-e^{-x}>x-x^2/2$ for $x=1/32$ give $pq>0.9$ and $p-q>0.029$.
On the nonconstant space $K$ contracts by at most $520/529$. From
any starting distribution the chance of holding at the reading is at
least $1/20-(520/529)^{256}$. Thus

$$
P_{\rm empty}(\text{ready})-P_{\rm pulse}(\text{ready})
>0.029[1/20-(520/529)^{256}]>1/1000 .
$$

This holds at every later load question too, unconditioned on intervening
answers. A meter blind to the extra half on load questions gives zero gap
with exactly the same motion. The [excitation definition and comparison
bound](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L133)
now apply. With $r$ independent repetitions and probability gap $\Delta$,
the midpoint test errs with probability at most $e^{-r\Delta^2/2}$.
The result concerns repeated preparations. One answer can be ambiguous.

## Could a fixed clock imitate motion?

Only use the two ready bits at successive load questions shared by 0 and 6,
or any fixed neighbours $i,j$. After $N+1$ ticks of $i$, skip 128 such
questions. At the next three, put $Z=\mathrm{ready}_j-\mathrm{ready}_i$
with ready coded as one and wait as zero. Compare
$C=E[Z_1(Z_2-Z_3)]$. Independent answers with any fixed endpoint biases
give zero, even with different biases in different preparations.

For one edge $h=0.65/30$, so now $K=(I+(pq/13)L)^{-1}$. Write
$d=e_i-e_j$, $A=K-K^2$ and let $\mu$ be the holder distribution at the
first of the three questions. The conditional mean is $(p-q)d$ and
load answers factor given the path. Therefore

$$
C=(p-q)^2\mu^T\operatorname{diag}(d)Ad > 3\times10^{-6}.
$$

For the inequality set $\theta=27/520$. The nonconstant eigenvalues of
$A$ are $t/(1+t)^2$ for $\theta<t\le6/13$ since each vertex has degree
three. The uniform contribution before multiplying by $(p-q)^2$ is
$d^TAd/20\ge\theta/[10(1+\theta)^2]$. Its error is at most
$3(1+\theta)^{-128}/8$ by Euclidean contraction, $\|A\|\le1/4$ and
$\|d\|=\sqrt2<3/2$. The certificate checks the inequality and evaluates
all 600 starting home and edge combinations.

**Control with loss.** Keep the initial pulse, readiness meter and offer
rates. Change the first successful transfer so its recipient puts the
half into inactive storage, outside the available reserve. This conserves
the extended budget. The active pulse survives until the next edge question
with probability $s=(1+3pq/13)^{-1}$. The mean signal vanishes after loss.
Even a start on that edge gives $C\le s^{129}(p-q)^2(s-s^2)<10^{-10}$.
This comparison changes the process that sustains the response.

**Resolution.** In the stopped archive we count from release, with no
prior tick cutoff. Pooling overlapping triples after skipping 128 questions
per edge gives $5/13842=0.000361$. Under the blind
meter the conditional standard deviation is $2p(1-p)\sqrt{2/13842}=0.000554$.
Overlapping terms have zero covariance there because the first unpaired
factor is centred. Including the early questions gives $-7/17682$.
This single stopped run cannot resolve the predicted contrast. The bound
uses uninterrupted continuations with no return condition. Time-dependent
detector errors and diffusing reserve remain alternatives to a particle
interpretation.

## What happens when the pulse can split?

**1 and 2b · Breakup and agreement.** In a separate preparation a strict
repair at 5 and 19 starts with opposite load deviations, either orientation,
and supplies two halves. A calibrated analyser keeps the upper doublet.
A paid setup splits the surplus across each of the 30 edges, four times in
each of two archives. Steering ends at the split. At each launch home take
the first subsequent successful transfer on its own list. Matching keys
mean direct reunion. Different keys require an outward move to an empty
neighbour before reunion. There are no triangles, so adjacency breaks.
Reordering unrelated payments cannot change that decision.

| Archive | Direct reunion | Separation first | Median ticks to first payment at a launch home | Range |
| --- | ---: | ---: | ---: | ---: |
| Watch | 33 | 87 | 17 | 1–204 |
| Balanced | 33 | 87 | 15 | 1–116 |

The four outward directions have weight $pq$ each and the two inward
directions $q^2$ each. Predicted fraction $2/(2+e^{-1/32})=0.674$ with
standard deviation 0.030 for 240 independent releases. Observed 0.725.
The [pair receipt](pair.json) excludes uninterrupted adjacency for this
preparation. Reunion alone cannot establish binding.

**2b · Domain.** The [single archive](reserve_pulse.json.gz) includes both
participants' reports. The reader reconstructs delivery to all 20 observers
in four versions. The [pair reader](pair.py) checks the
[transfer projection](pair_inputs.json.gz) and also supports re-extraction
from the two original archives. The clocks count ready answers. Neither
delivery versions nor contact distances calibrate spacetime. The [candidate
check](../README.md#reproduce-the-result) verifies both receipts and
the finite bounds. The [replay](replay.py) also regenerates the single run.
