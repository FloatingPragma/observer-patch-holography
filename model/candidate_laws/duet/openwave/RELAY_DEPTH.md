# How much of a relay can one listener recover?

**Observer 18 can distinguish a two-stage release from a slower single
stage by counting ordinary returns before payment.** The predicted mean
durations are 7.111 and 7.115 ready ticks. The chance of *no* ordinary
return before payment is about one quarter on the first route and one
third on the second. The stronger test below allows the single stage
any persistent rate, even one chosen afresh for each trial.

[Native execution and receiver](relay_depth.py) · [Recorded answers](relay_depth.json.gz)
· [Counts and calculated probabilities](relay_depth.json) · [Duet](../SPEC.md).
Run `python -B -m model.candidate_laws.duet.openwave.relay_depth` at the
repository root. Add `--replay` to regenerate the compressed archive's
contents. This is a measurement on the model with a supplied preparation,
addresses, offer frequencies and payees.

## 2a · One local record

Take the first accepted stable comparison on face 8 as 18's origin.
Count every subsequent ready answer at 18 through the first payment,
even when someone else waits. Call the count $T$. Count also the
accepted **stable** comparisons strictly between those events. Call
that count $S$. A payment brings two half units. The receiver needs
only its own local order, answers, acceptance and amount. The arm
labels identify ensembles. No upstream record enters the score.

| Pending at the origin | Trials | $S=0$ | $S=1$ | $S\ge2$ | Mean $T$ | Mean score |
|---|---:|---:|---:|---:|---:|---:|
| Two releases | 512 | 129 | 131 | 252 | 7.072 | .629883 |
| One slower release | 512 | 189 | 97 | 226 | 6.910 | .504883 |

These are **samples**. The preselected score is zero, 1.5 or 0.5
for the three respective bins. It tests a difference across fresh
preparations. A single arrival cannot tell the receiver how many
releases occurred. The detector deliberately ignores any other
information available through shared records.

## 1 · How the law prepares the three payments

On L0 start a double at the first home and a vacancy at the last home
of each of these paths. All other loads are single. Start all hands
at $e_4$ and all edges blank.

* $0\to4\to3\to2\to9$
* $5\to1$
* $13\to14\to19$

In half units give each initial double $10+$ the number of edges
on its path, each intermediate home 13, each vacancy 11 and all
untouched homes 12. Address the forward transfers in order through
acceptance, with native analysers. The three cancellations leave
single loads everywhere and price 12 halves at every home.

A face with signed contrast $c$ on five edges pays $2(2|c|-5)$
halves when this is positive. It subtracts the oriented cycle times
the sign of $c$. At the three relevant faces the contrasts progress as

$$
(3,-2,-2)\ \longrightarrow\ (-2,-3,-2)\
\longrightarrow\ (-1,2,-3)\ \longrightarrow\ (-1,1,2).
$$

Thus 0, 1 and 8 release in that order, paying homes 0, 5 and 18.
The first two faces share 1 and 2, and the last two share 9 and 19.
Each payment comes from the work released on its own face. The
payee on each earlier face is outside the later ones. No earlier
payment changes the listeners' prices.

For the first arm obtain the stable origin on 8, then draw uniformly
from $(0,1,8)$ at **every** offer until payment at 18. Keep offering
faces that have already released. For the second arm complete 0 before
the origin and use $(1,8,8)$ afterwards. The relative placement of
the disjoint meetings on 0 and 8 is a preparation instruction. The
face lottery differs from the unrestricted mixture in the specification.

All 1,024 histories reached payment. They contain 35,612 comparisons
including 20,205 waits. The replay checks the budget throughout,
equal final loads and all twelve final contrasts within the stable
interval. It checks consensus and floods the comparison references
to all twenty homes. The archive retains operations, local versions,
ticks, answer vectors, outcomes and price changes. The reading at 18
is reconstructed even with the archive in reverse order.

## 2a · The finite prediction

Face readiness is diagonal in the score basis. For the probabilities
of **all** these words we may first draw a score at each home with
its post-preparation weights and then use independent ready bits
at the corresponding rates. Multiplying each word's diagonal effects
and summing over scores gives exactly this mixture. Repeated marks
condition the same draw. This representation does not require a
hidden score measurement. Averaging over a completed prefix leaves
the original mixture because each fixed-rate prefix terminates almost
surely. All the rates on this finite panel are positive.

Write $P_k$ for the product of ready rates on face $k$ at the
relevant prices, and $w_k$ for its offer weight. Conditional on
the scores, ignore offers other than an acceptance at 8 or on the
current triggering face $k$. The probability the next of these
events is on 8 is

$$
q_k=\frac{w_8P_8}{w_8P_8+w_kP_k}.
$$

Hence the number of stable returns during that stage is geometric
on $0,1,\ldots$ with tail $q_k^n$. At fixed scores the two stages
are independent. They can be correlated after mixing. With
$h=(1-q_0)(1-q_1)$, the probabilities of zero and one are $h$ and
$h(q_0+q_1)$. For a single stage they are $1-q$ and $(1-q)q$.

**One-stage bound.** For any persistent geometric threshold the
mean score is $1.5q-q^2\le9/16=.5625$. The bound survives arbitrary
mixtures. For the two-stage route the mean at fixed rates is

$$
\tfrac12+(1-q_0)(1-q_1)(q_0+q_1-\tfrac12).
$$

At equal prices each unshared ready factor differs by at most
$\exp(\gamma/16)$, $\gamma=(3+\sqrt5)/2$. The faces have five and
three unshared homes per side respectively. Thus $.30<q_0<.70$
and $.37<q_1<.63$. The expression is concave in each argument
separately. Its least corner value is **.57497**, already above
the one-stage ceiling.

**Independent check using the shape of the count distribution.**
$D=\Pr(S\ge1)^2-\Pr(S\ge2)$ is $-\operatorname{Var}(q)$ for one stage
and $E[hq_0q_1]-\operatorname{Var}(h)$ for two. The same intervals
give $D\ge.21(.2331)-(.441-.111)^2/4=.021726$ for two.
Use distinct trials for the squared probability. The estimates
are $.0670\pm.0243$ and $-.0439\pm.0201$ respectively, with
jackknife standard errors. This reuses the same observations.

**Sampling uncertainty.** For the two-stage sample the preselected
product of $1+0.2(W-9/16)$ over scores $W$ is **51.77**. Under
independent single-stage trials every factor is positive with
expectation at most one. The probability of a product at least
this large is at most $1/51.77\approx.01932$ by Markov's inequality
(using the unrounded product). This bound applies to that fixed test
alone. It gives no odds for a physical theory.

### Checking how closely the durations match

The program also calculates the expected counts independently of
the sampled frequencies. All load comparisons meet upper inputs
on blank edges. The strict sign is global on this sector. Waits
and the work meter act by scalars, and the two port turns are
followed by exchange. Each newly read single is left alone until
the face measurements. For its outgoing vector $v$, the two native
mixed tags together have probability $|v_3|^2$. Each gives score
zero with weight one half. Thus the effective low-score weight
is $|v_3|^2/2$ independently at each written home.

Sum over all $2^{10}$ assignments. At fixed scores the mean $S$ is
$\sum_k q_k/(1-q_k)$. At each ready tick of 18 the other four
members accept with probability $P_8/r_{18}$, where $r_{18}$ is
18's own rate. Since exactly $S+1$ acceptances occur through payment,
$E[T\mid\text{scores}]=(1+E[S\mid\text{scores}])r_{18}/P_8$.
This follows by summing over every tick reached before stopping.

| Pending | Predicted mean $S$ | Predicted mean $T$ | Predicted zero | Predicted one |
|---|---:|---:|---:|---:|
| Two | 2.005058 | 7.110665 | .249974 | .249687 |
| One | 2.005525 | 7.115051 | .333089 | .222020 |

## 2b · Which comparison is still missing?

A time-varying single threshold or a classical two-stage relay
could give the same result. This check establishes sensitivity to
a sequence of releases under specified exposures. OW-27 needs
[calibrated clock accrual and a light comparison](GRAVITY.md)
at matched events. Vary the offer frequencies on the same route
and predict a transverse return with an independent ruler. OW-29
still needs [paired field evolution](FIELD.md) on those records.
A count of stages alone supplies neither a physical range nor a
wave equation.
