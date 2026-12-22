# Can the clocks weigh the work and predict where a payment goes?

**Duet Contrast is an experimental change to [Duet](../../README.md).
The final law is open.** On the 20-home sphere, observers can recover
the approximate size of a stored bill from the clocks of a released
probe experiment. They know the endpoints, the response rule and the
price unit. The same response predicts a bias toward the slower
neighbour only when the recipient waits. Two ready answers give the
opposite bias. Neither gate supplies a rest frequency in the moving
price record.

[Candidate](candidate.py) · [Releases](release.py) · [Records](releases.gz)
· [Independent audit](audit.py) · [Clock inference](weigh.py)
· [Readings](work.json) · [Mode calculation](spectrum.py)

## 1 · What changed in the rule?

The [ordinary Duet control](../../openwave/echo/README.md) allows a
permanent signed record with no corresponding delay on the neutral
clock. Here we test two design choices, both made with that limitation
in view.

* At publication each endpoint reads its share of the stationary work.
  In half units this is $w_i=\sum_{j\sim i} e_{ij}^2$. Begin with
  zero memory. At each previous-version exchange take the mean of the
  fixed local bill and the three neighbours' last memories. Freeze the
  final value $m_i$ for the next measurement interval. Add $m_i$ to
  the half-unit price in the local readiness operator. The memory
  affects admission only. It adds no energy to the conserved ledger.
* On a directed reserve question, a ready donor pays a waiting receiver
  if the donor can afford it. Keep both quantum filters. Compare with
  the same new memory and a gate requiring both ready. The address,
  direction lottery, load and face operations are those of Duet.

The two changes are separable. With no memory the clock cannot
locate the stored work here. With reciprocal gating the new memory
slows both directions of an encounter. The controls explain why
a shared clock gradient alone would be insufficient.

### How the preparations finish

Give 0 a double, 1 a vacancy and the remaining homes one load.
Repeat with the two signs reversed. Use floor prices six, upper
hands $e_4$ and blank contacts. Until the first publication the
memories are zero. Request the strict comparison with both receiving
instruments in the energy basis. Its two unit load costs leave one
unit of squared writing and return two reserve halves, one at each
end. The signed reading has magnitude one. No face can pay out.

Book the two halves to one home $h$ along shortest lists with ties
broken by address. Keep all retries under the actual gate. Publication
uses the previous-version neighbour exchanges for consent and delivery
on this graph. The five exchanges start from the recorded writing.
Their index is a communication depth. No clock reads it. From here
let the complete random law run until the first payment, then deliver
again. There are no further moves of load in this sector.

Run each gate from all 20 homes with both signs. At 2 and 9 add a
blank with the same two spare halves and an actual cancellation with
the memory disabled. All 88 runs finished, with 7,720 booked and
453,974 free comparisons. Seeds are `[2026122119,gate,opening,h]`
in [generator order](release.py). The uncompressed journal SHA-256 is
`4c1e03517ab1142b8000ba44955460ab0a6289c2b28eab457eda6013cecc8d35`.
These are new records of this variant. The publication boundaries,
upper preparation and guide are supplied. We have no general
settlement proof for the variant.

## 2a · Weighing the stationary writing

For contact adjacency $A$, the memory at the five exchanges is

$$
m=\sum_{k=0}^4 A^k w/4^{k+1}.
$$

The checker counts walks from each clock back to the two endpoints,
independently of the forward exchange. The polynomial is invertible
on this graph and the sum of its entries on a unit source is
$2[1-(3/4)^5]$. An empty source has zero memory. Reversing the
sign leaves the prediction unchanged.

Give the estimator only the unit profile $m$, the incoming prices
$q$ in halves and the replies. Leave the amplitude $s\ge0$ unknown.
At each home $i$ the predicted ready probability is

$$
p_i(q,s)=\exp[(3+\sqrt5-q-sm_i)/32].
$$

The formula follows because the hands stay in the upper plane.
A general input at a fixed price has the same *multiplicative*
readiness change $\exp(-sm_i/32)$ for the next question. Later
postselected hands need not agree. An unknown price coefficient
could trade against $s$. This is an instrument for the declared
work unit.

Withhold launches from 2 and 9. On the other 36 launches with a
waiting recipient, use only questions involving $h$ between release
and its first payment. All answers at those questions count. The
first reader uses the five participants of each face. The second
uses the two participants of each load question. Neither reads the
signed amount, reserve outcomes or the other's clock answers.

| Clock | Ready / answers | Estimate in work units | Simultaneous 99% interval |
|---|---:|---:|---:|
| Face | 99,698 / 103,540 | 1.150 | .549 to 1.820 |
| Load | 41,475 / 43,776 | .971 | 0 to 2.296 |

For each reader sum the Bernoulli log likelihoods $L(s)$ conditional
on the incoming prices and selected questions. A ready term is
linear, a wait term concave. Keep the interval with
$L(1)-L(s)\le\log 200$. Under $s$ the likelihood ratio against
the fixed unit alternative has conditional mean one at each included
question. Ignoring the other questions multiplies by one. Stopping
preserves the expectation bound by nonnegativity. Markov's inequality
and a union bound give the stated coverage, including common stopping
events. The error bars refer to the programmed law and independent
launches. The face interval excludes zero. The load interval includes
zero. Both contain the independently recorded bill of one.

## 2b · From a clock to a destination

Until the first payment only $h$ can pay. For a neighbour $j$ put
$r_j=p_j(6,s)$. The payment weight is $b_j=r_j$ on two ready
answers and $b_j=1-r_j$ for a waiting recipient. Every direction
is offered with probability $1/600$. The payer's ready probability
is common to all three. Thus the destination probability is
$b_j/\sum b$ and the mean payer ticks through payment are
$82.5/\sum b$. This includes ready answers on other questions.
The [branch check](audit.py) enumerates all four answers at all
60 directed contacts for each gate, independently of the estimates.

| Payer and destination | Face prediction, waiting gate | Unit bill | Two-ready gate, unit bill | Blank |
|---|---:|---:|---:|---:|
| 2 to 1 | .4269 | .4169 | .3309 | 1/3 |
| 9 to 2 | .3610 | .3577 | .3327 | 1/3 |

At the waiting gate both signs from 2 paid 1. From 9 the destinations
were 18 and 2. The [full table](work.json) also gives the other
receivers and the blank and zero-memory trips. Two releases per site
cannot establish these probabilities empirically. The directional
inequality is a finite consequence of the operator. Neither a shared
distance to the writing nor a force law enters it.

## Why this motion cannot supply a rest beat

This obstruction extends beyond the chosen memory. With any fixed
positive readiness profile strictly below one, write $a_i(k)$ for
the readiness at home $i$ with $k$ spare halves and $b_i(k)$ for
its receiving factor. The rate for an allowed payment from $i$ to
$j$ factors as $a_i(n_i)b_j(n_j)/600$. At fixed total the weights

$$
\pi(n)\propto\prod_i\prod_{k=1}^{n_i}\frac{b_i(k-1)}{a_i(k)}
$$

satisfy detailed balance by cancellation at the two affected homes.
This proof works for arbitrary positive local departure and receipt
factors with the same proposal rate in reverse. For two ready
answers the price factors telescope to a constant at fixed total.
For a waiting receiver the share of the two halves in equilibrium
rises to .07048 at 0 and falls to .04529 at 13, compared with .05
at both homes under reciprocal gating. These are calculations on
the proposal process.

Now change to a clock a home actually reads. Let $Q$ have the jump
rates above and zero row sums. Let $D$ be the positive diagonal
probability of a ready face answer at 0. Such a mark cannot be a
payment. The holdings at successive marks have transition matrix

$$
K=(D-Q)^{-1}D.
$$

Before the first mark, the matrix of all other events is $I+Q-D$.
Sum its powers and multiply by $D$. The same argument applies to
ready load answers at 13. Detailed balance makes $-Q$ positive
semidefinite in the stationary inner product, with just constants
in its kernel by connectivity. Consequently $K$ is self-adjoint
with weights $\pi D$ and its eigenvalues are $1/(1+\lambda)$
for nonnegative generalized eigenvalues of $(-Q,D)$. Every
nonconstant mode decays without oscillation. The checker verifies
both matrices on all 210 placements. At the waiting gate the largest
nonconstant eigenvalues are .999620 and .999639. Slow decay is
possible even without a rest beat.

**Limit.** This rules out a sustained rest oscillation in this
settled reserve channel on those clocks. It leaves the quantum hand,
a coherent travelling amplitude and other clocks open. There is no
established inertial mass, calibrated proper time, gravitational
coupling or electron here. A directional preference induced by the
payment gate also has a purely local explanation.

## Reproduce

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_contrast.release --generate
python -B -m model.candidate_laws.duet.experiments.duet_contrast.audit
python -B -m model.candidate_laws.duet.experiments.duet_contrast.weigh
python -B -m model.candidate_laws.duet.experiments.duet_contrast.spectrum
~~~
