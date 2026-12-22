# Can a clock predict the direction of a payment after the detector changes?

Duet Race is an experimental L0 law. **The ratio of two local clock
responses gives the odds of a payment when both sides can afford it.**
It works for either sign of the original source and for arbitrary
incoming hand preparations. This is a result for a particular choice
of contact rule. The final law remains open.

The [first panel](response.json) alone leaves a fair direction
possible. A [reversal test](GRADIENT.md) uses three units of stored
work and compares actual payments across the same contact.

[Law](candidate.py) · [Releases](release.py) · [Responses](services.gz)
· [Clock inference](reader.py) · [Holdings](balance.py) · [Checks](test_race.py)

## 1 · What is changed?

Run [Duet Split](../duet_split/README.md) to settlement. Require
singles and stable faces. At publication, take the signed contact
reports and compute [Duet Contrast's posted memory](../duet_contrast/README.md).
Each endpoint adds the squared readings on its incident contacts
to get $w_i$. Start the memories at zero. In each of the five
neighbour exchanges, replace the local memory with one fourth of
$w_i$ plus one fourth of the sum of the three preceding neighbour
memories. Call the final result $m_i$ and put $a_i=\exp(-m_i/32)$.
No work is added to the ledger. The publishing boundary is supplied.

A posted price changes the ready probability by the factor $a_i$
at every hand score. Load and face questions use the posted price.
On a reserve contact toss the usual fair coin to nominate the
donor. Only the donor uses the posted price. The other home uses
its ordinary store as a reference. Keep both quantum answers. If
either waits, ask the pair again with a fresh fair coin. At joint
readiness, the nominated home pays one half if it has one to spare.
Otherwise both record empty. This ends one comparison even when
no payment was possible. The decision to keep the pair together
through retries and the different roles are parts of the design.

### Why change the roles?

Let $x,y$ be the two current ready probabilities including the
posted memory. Requiring two ready answers whatever the role gives
equal odds of the two paying directions. If the receiver has to
wait, the probability of choosing the second donor conditional on
a successful gate and adequate funding is

$$
\frac{y(1-x)}{x(1-y)+y(1-x)}.
$$

Put a unit writing on 0–1. At seven halves each, with upper hands
at 0 and 6, this probability for 6 to pay 0 is .53647. Keep 0's
upper hand and give 6 a ground hand. It becomes .21910.
This is a calculation on the earlier gate at a fixed pair of
prices. It depends strongly on the receiver.

There is a general obstruction. At fixed donor response, any
gate using a single binary receiver answer and fixed probabilities
of accepting it has weight $c+d r a$, where $r$ is the unposted
receiver rate. For two distinct posted factors $a,b$, the ratio
$(c+d r a)/(c+d r b)$ can be independent of the common detector
rate $r$ on an interval only if $cd=0$. One case is constant.
The other favours a faster receiver. A preference for the slower
receiver which is independent of this calibration needs some other
comparison. Here the two **directions** of the same pair supply it.

## 2a · Why the two detectors cancel

At any retry on $i,j$, let $r_i,r_j$ denote the instantaneous
reference probabilities. They can differ and change after any
failure. The conditional joint success weights by payer are

$$
\frac12 a_i r_i r_j,\qquad \frac12 a_j r_i r_j.
$$

The hands are product preparations conditional on the earlier
detector answers. More generally the ready effect is multiplied
by the same scalar at each site, so the common product can be
replaced by the joint reference probability. The code implements
the product case. The ledger is finite here, readiness has a
positive lower bound and every comparison ends almost surely.
At every possible final attempt the conditional probability of
$j$ being chosen is therefore

$$
p_{j\to i}=\frac{a_j}{a_i+a_j}.
$$

Summing the stopping histories preserves it. This conclusion
allows arbitrary intervening waits, changing hand populations
and different apparatus at the two sites. The odds are for the
nominated payer on joint readiness. To test **actual** payments
with this law, select comparisons with both prices above the
floor **before** the first coin. Conditioning on payment alone
would bias the answer.

### Calibration on the same travelling signs

Rerun all 1,920 [route reversals](../duet_split/TRANSFER.md)
from their openings. The complete comparison records through
settlement agree byte for byte with the [first archive](../duet_split/other.gz).
The earlier payments, flight, local ticks and cancellation now
precede the new comparisons in each run. After cancellation the
stable writing on 0–1 has squared cost one. The posted values
at 0 and 6 are .3955078125 and .1103515625. Give that pair 128
comparisons. The answers include 303,403 questions and 245,760
joint approvals.

Calibrate on the 887 starts with the upper preparation at 6 and
final phase tag 4 at 0. Both stay on the upper score through all
reserve questions. For each offered price $q$ in half units the
reference probability is $r(q)=\exp[(3+\sqrt5-q)/32]$. Estimate
the active factor by a single Bernoulli likelihood per site,
using $a r(q)$ on its donor attempts and retaining every wait.
The likelihood conditions on past offers and prices, without
fixing the number of retries.

| Home | Active factor | Simultaneous 99% interval | Specified | Reference estimate |
| --- | ---: | ---: | ---: | ---: |
| 0 | .99031 | .98629 to .99412 | .98772 | .99920 |
| 6 | .99603 | .99311 to .99881 | .99656 | 1.00000 |

For each active factor in $(0,1]$ keep likelihoods within a
factor of 200 of the specified law. Under a proposed factor
the ratio of the specified likelihood to its likelihood has
expectation at most one, including at the stop by nonnegative
martingale convergence and Fatou's lemma. Use a union bound
for the two active factors. The reference column is a separate
diagnostic.

The two clocks predict .50144 for 6 to be chosen, with interval
[.49974, .50316]. The exact rule gives .50223. Withhold all 960
ground preparations at 6 and the other 73 upper starts. Of
132,224 approvals there, 66,542 selected 6, or .50325. A 99%
Hoeffding radius is .00448. Among these approvals, 17,750 of
35,351 with two funded directions paid toward 0. The comparison
is too small to establish preferential movement on its own.

### What if replies go missing?

The [Duet efficiency comparison](../../openwave/five_receivers/EFFICIENCY.md)
asks which losses a reader can tolerate. Here there is a second
way to separate clock and detector. Keep **only the local ready
marks and their roles**. On any attempt the probabilities of a
ready mark in the donor and reference roles are $a_i r_i/2$ and
$r_i/2$. Condition on such a mark at this home alone. The odds
of the donor role are $a_i$, even with a changing hand and price.
The same ratio holds for a retained mark when the retention rate
can depend on earlier records and home but is the same across the
two roles on that attempt. Requiring a partner's reply as well
would change the comparison.

On all 1,920 starts, 0 records 140,747 donor and 142,727 reference
ticks. Home 6 records 131,456 and 131,763. The two count ratios
give .98613 and .99767 and hence .50291 toward 0. This secondary
estimate reuses the first panel. It supplies no independent score
for it. A common fixed donor-to-reference efficiency ratio at
both sites cancels in the direction odds. Separate unknown
ratios at the two homes can imitate the whole effect.

## 2b · A clock both participants read

Both participants can match the joint approvals, including
empty offers. Let $L$ be their total spare halves and $n$ the
number at 0. They start at $n=1$. At each shared approval,
increase $n$ by one with probability $p_{6\to0}$ and decrease
it otherwise, staying at either limit when a donor is empty.
These are transitions on a shared event count. There is no
claim about elapsed time between the events.

Detailed balance gives stationary weights proportional to
$(a_6/a_0)^n$. The [finite calculation](balance.py) starts at
one and propagates the first two moments of the cumulative
holding through 128 approvals. The table gives mean holdings
per approval in the reserved starts. Errors are conditional
standard errors under the clock estimate, excluding uncertainty
in the calibration.

| $L$ | Starts | Predicted | Observed | Standard error | Fair |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 417 | .50144 | .50378 | .00216 | .50000 |
| 2 | 208 | 1.00382 | 1.00056 | .00863 | 1.00000 |
| 3 | 408 | 1.49536 | 1.50668 | .01164 | 1.48828 |

A local price comparison explains all these effects. The work
travels across a supplied contact. Neither a ranging experiment
nor a freely falling observer has supplied an independent
acceleration, curvature or proper time. The earlier hand clock
can still be an internal transition. A measured momentum, rest
mass and particle identity remain open.

## Replay

The first 1,920 preparations use the [second-route seeds](../duet_split/TRANSFER.md).
Use [202612218,5,i] after publication with the same indices.
Uncompressed post-publication JSON SHA-256
`c3e4ea188a143423828478f93c965786adaeb342fbb575b8b05d35b56020730c`.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_race.release 6
python -B -m model.candidate_laws.duet.experiments.duet_race.reader
~~~
