# Which clock type can the neighbours recover on one history?

**The three neighbours of each home can each infer its clock
type from payments to themselves.** They need their own ready
ticks, the price offered and whether they received a half.
On L0 with a positive finite supply of spare halves, 1,024
qualifying offers per directed link give a probability below
.000021 that **any** of the 60 decisions is wrong. No observer
needs a preparation label or a view of the donor's hand.

[Reader and seed replay](paid_stream.py) · [Receiver records](paid_stream.json.gz)
· [Error and archive checks](../test_duet.py) · [Local clock comparison](SECTORS.md).
These are a finite inference, a retrospective check on a released
pulse and separate simulated follow-ups.

## 1 · When a label survives

Take all loads single and the faces stable on L0. Distribute
$M\ge1$ spare halves arbitrarily. Do not intervene thereafter.
Quiet turns and ready and wait filters at a home preserve the
triplet T and doublet D. Reserve payments move the spare halves
without exchanging hands. Thus the [joint block argument](QUIET_MEMORY.md)
applies even with changing prices. The complete law of reports
is a mixture over the fixed patterns of these two types. In a
coherent preparation the type is an inference about the history.
There is no need to insert a measurement at the opening.

## 2a · A payment detector independent of the donor's answers

For each neighbour $i$, listener $h$ selects directed reserve
offers $i\to h$ at which the *incoming* price at $i$ is 3.5
and $h$ itself answers ready. Count these in order on the local
record of $h$. Include every donor failure. A hit is an increase
of half a unit in $h$'s own reserve at the contact. The detector
does not use the donor's reply or any stored probabilities.

On this choice of offer the donor can afford the payment. Its
ready probability therefore equals the conditional hit probability.
Even conditional on the listener's ready answer and any prior
record, the [ready effect](../SPEC.md) has the following bounds
within the indicated block.

| Donor type | Hit probability |
|---|---|
| T | $e^{-3.5/16}\le p\le e^{-2.5/16}<.856$ |
| D | $p=e^{(\gamma-3.5)/16}>.946$ |

For a product preparation this follows from the independent local
filters given the history. More generally applying the listener's
filter first leaves the donor in the same block. The bounds are
uniform on that block. Conditioning on a separate *later* selection
could invalidate the test.

**The sample fills.** The finite graph is connected. A specified
sequence of transfers can place exactly one spare half at $i$
starting from any allocation. Route one in if empty or route
the excess out along one edge. A further specified payment to
$h$ yields a qualifying offer. At fixed finite $M$ there is a
common finite bound on the sequence length and a positive lower
bound on the probability of every necessary ready answer, since
the price never exceeds $3+M/2$. Repeating the conditional
opportunity argument gives infinitely many qualifying offers on
every directed link almost surely. This provides no short
deadline on a receiver's clock.

**Decision.** Call D if at least 930 of the first 1,024 offers
qualify as hits. Couple each selected hit to a fresh uniform
variable at its conditional probability. The T count is bounded
above by a binomial count of rate .856, the D count below by
one of rate .946. This argument allows the qualifying times and
the intervening turns to depend on the past. The [integer
sums](../test_duet.py) give

| Error | Probability at most |
|---|---:|
| T called D | $3.114\times10^{-7}$ |
| D called T | $3.405\times10^{-7}$ |
| Any error on 60 directed links | $2.1\times10^{-5}$ |

The last line uses a union bound. The links can be correlated.
At the same fractional threshold on growing prefixes each error
bound decreases exponentially in the length up to rounding. Thus
the decisions stabilize correctly almost surely. For example,
centering a Bernoulli variable of parameter $p$ gives log moment
generating function with value and slope zero at zero and second
derivative at most $1/4$ everywhere. Bounding it by $\lambda^2/8$
and optimizing the exponential tail at a gap $\epsilon$ gives
$e^{-2n\epsilon^2}$. The sum of the tail bounds beyond any given
prefix tends to zero.

## 2b · Which information becomes shared?

Each home can compare its three neighbour reports with the reports
at the other ends through the [shared event keys and copying
rule](HISTORIES.md). For any finite reports every required adjacent
comparison recurs almost surely under the lottery, so the reports
can also be relayed across the connected graph. The 60 tests
can agree on a single map of 20 types without matching elapsed
times at different homes. The types stay at the homes in this
experiment. The spare reserve travels. A mobile particle carrying
a type is a [different comparison](row_04/MOBILE.md).

### What remains hidden after a strict cancellation

Apply the test after the face match in the
[strict phase experiment](PAID_STRICT.md). Listeners 2 and 5 can
each read the type at 1 from payments on **the same** subsequent
history. They can start counting at their own first shared contact
with 1 after the face, identified by matching its records. This
late inference does not require a second
preparation. The two listeners' decisions refer to one pattern
drawn with the weights in the comparison.

For this inference use the almost-sure limiting call. A finite
decision can still err. If T is recovered, the phase tag at 1 must have been lower.
If D is recovered, both tags are still possible. For known
$s$ and $X=+1$, write $t_s=(1+sv)/4$ as in the strict comparison.
The conditional probability of the lower tag given D is
$t_s/(1-t_s)$, about .75562 on plus and .07481 on minus.
The face filter multiplies both D contributions by the same
factor. One contribution is the upper part of a lower-tag output,
the other a pure upper tag. D readiness is scalar at every price.
Thus no later sequence of turns and payments can tell these
contributions apart. Omit all copies of the original tag in
this test. Recovering the type is strictly weaker than recovering
that detector reading.

## An archival check and its limitation

In the [OW-04 pulse](row_04/pulse.json), all hands were in D
and one spare half moved freely until its first return to 0
after visiting 19. The [receiver check](../test_duet.py) reads
the verified local lists, using [the original file and journal
hashes](row_04/pulse.py). The receivers counted **103 payments
in 117 qualifying offers** on 50 directed links. That is an
unusually high number of misses under the D calibration.

The stopping rule matters. At each qualifying offer in this
all-D preparation the hit probability is the constant
$p=e^{(\gamma-3.5)/16}$. All possible receivers have the same
floor price and readiness. The address of the next successful
payment is uniform among neighbours independently of the number
of missed qualifying offers before it. The stopping route to 19
and back uses those addresses alone. Conditional on 103 moves,
at least 14 earlier misses has probability

$$
 \Pr[\operatorname{Binomial}(116,p)\le102]
 =.00378837\ldots .
$$

The last offer is a success. The formula counts fewer than 103
successes through offer 116. This conditions on the route length,
leaving the number of proposals free. The original generator
would abort at 100,000 proposals. Given a route of 103 moves,
the chance of such a delay is below $10^{-60}$. Indeed the move
probability per proposal is $q=p e^{(\gamma-3)/16}/200>.0046$,
independent of direction. For a binomial move count $B$ through
100,000 proposals, the probability $B\le102$ is bounded by
$2^{102}\mathbb E[2^{-B}]=2^{102}(1-q/2)^{100000}$.
Thus conditioning also on completing within the cap changes
none of the displayed digits.

If one also fixes the archive length of 27,149 proposals,
27,046 were non-moves. Conditional on a non-move the probability
of a qualifying miss is $q(1-p)/[p(1-q)]$. This value holds at
each location and is independent of the next successful direction.
The binomial tail for at least 14 misses then becomes .01450246.
This last check uses the simulator's proposal count solely to
audit the archive. The payment detector requires no such count.

This is a retrospective diagnostic
on a known, short, stopped record. The [seed replay](row_04/replay.py)
checks the original outcomes. The archive falls far short of
1,024 offers on any individual link.

## Two fixed-length follow-ups

On the same graph with the same single spare half at 0, prepare
every hand in the upper direction $e_3$. Repeat with every hand
in the ground direction $e_0$. Use fresh seeds 20261221201 and
20261221202 respectively. Keep all three kinds of proposal,
both readiness answers, all waits and turns. Stop at 1,024
qualifying offers in each run. The seeds, common-type comparison
and 930 cutoff were chosen before these draws.

These runs test a **common** type, so their receivers pool the
qualifying records across links. No other donor can make a
qualifying offer while the unique spare half is at $i$. Order
the records by $i$'s own questions up to the payment, then use
the next holder's questions after that same event. This gives
one count without a global clock. All the conditional bounds above
apply to this pooled test. Neither sample gives 1,024 offers per
directed link.

Each [archive](paid_stream.json.gz) row contains the donor and
its question count, the receiver and its question and tick
counts, the two incoming reserves and the receiver's final
reserve, all prices in halves. Only selected offers are stored.
Reproduce the detector from the retained records with
`python -B -m model.candidate_laws.duet.openwave.paid_stream`.
Add `--replay` to regenerate all the proposals and check the
selection from the two seeds.

| Preparation | Hits in 1,024 | Qualifying offers per directed link | Decision |
|---|---:|---:|---|
| Upper | 965 | 6–34 | D |
| Ground | 862 | 10–27 | T |

All 60 directions contributed in each run. The D prediction is
969.08 hits with standard deviation 7.21. The chance of 965
or fewer is .30422. The large deficit in the retrospective
pulse did not recur here. In T the conditional probability can
change after every turn. The upper bound controls classification
error without predicting a single binomial mean for that run.

The controls distinguish two preparations under the same
payment rule. They establish neither a lifetime for a radiated
particle nor a physical energy for an individual tick.
