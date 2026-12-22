# Electric work from one neutral history

**The visits recorded by home 5 give a prediction for a different
experiment with charged probes.** For an equal mixture of the six
shortest routes from 0 to 13, the finite prediction agrees exactly
with the mean signed bills on all 30 contacts. A single cancellation
at 0–1 gives a contrast of 1 where the calculation without circulation
would give 19/30.

[Calculation](profile.py) · [Results](profile.json) ·
[Neutral history](LANDMARKS.md) · [Signed probes](../DIPOLE.md) ·
[Single cancellation](WEIGH.md)

## 2a · What the three instruments measure

* In the same 8,192 consecutive returns, 5 asks which other homes
  the payment chain visited. Each recipient can supply its own
  incoming price and answer. Only the identified local questions
  enter the estimate. No durations or electric work enter it.
* In the [six-route comparison](../DIPOLE.md) a pair cancels after
  the positive sign moves from 0 to 13. On fresh preparations, reverse
  the probe sign at each contact $a<b$. Take the difference of the
  two debits $(W_- - W_+)/4$, averaged equally over the six routes.
  Each route has the same source selection probability. These are
  calculations on selected histories, including very rare branches.
* In the [short control](WEIGH.md) use the written contact A of AA.
  Two opposite approaches give strict credits $+3,-1$. The magnitude
  of their difference divided by four is one. Both sign conventions
  give the same magnitude.

The work experiments were already on file. This is a retrospective
comparison with separate preparations under the same rule. The exact
prediction and the sampled estimates have different uncertainties.

| Contact steps from 13 | From the neutral sample | Exact prediction | From mean signed bills |
|---|---:|---:|---:|
| 0 | .5729 ± .0107 | 7/12 | 7/12 |
| 1 | .2486 ± .0080 | 1/4 | 1/4 |
| 2 | .0847 ± .0040 | 1/12 | 1/12 |

Reflect the sign for distances 5, 4 and 3 respectively. These are
potentials with zero spatial mean. The actual test compares contact
differences, including zero differences. The 30 tests share routes
and obey linear constraints.

## A detector without a supplied potential

Follow the [landmark protocol](LANDMARKS.md) separately for each of
the other 19 homes $t$. On the marked sender's reserve offers where
the sender answers ready, let $p=d z^h$ be the probability that the
recipient answers ready at its incoming reserve. Use the
[upper-hand calibration](ECHO.md). Start a product $W=1$ in each
report. Multiply by $r/p$ on a payment and by $(1-r)/(1-p)$ on a
recipient wait. Stop at the first visit to $t$ or first return to 5.
Record the corresponding hit bit $H$. The constant $r=24/25$ controls
the variance. Any fixed $0<r<1$ gives the same mean prediction.

Before the recipient answers, each neighbour has probability $1/3$.
Weighting changes the probabilities of its two answers to $r,1-r$.
All intervening unmarked questions retain their conditional law.
Summing over terminating words therefore gives, conditional on
the past at the start of **each** report,

$$
\mathbb E W=1,\qquad
\mathbb E(WH)=f_t,
$$

where $f_t$ is the probability a simple uniform walk visits $t$
before returning to 5. Indeed, in the weighted comparison each
successful departure chooses a uniform neighbour. Both laws terminate
almost surely by the bounded positive chance of a prescribed path.
This computation reweights recorded outcomes. No payment rule changes.

### Finite noise check

For an interior home $i$, let $T_i$ be the expected number of uniform
steps to reach 5 or $t$. Set $F_i=1+T_i/10$, with terminal values 1.
For the initial 5 before it departs use $F_*=4$. The checker verifies
the integer equations for $2T_i$ on all 19 problems, with $T_i\le25$.
It also certifies for each nonterminal sender, including the initial
one, that

$$
\frac13\sum_{j\sim i}\max_{p}
\left(\frac{r^2}{p} F_j+\frac{(1-r)^2}{1-p} F_i\right)< F_i .
$$

For the initial question use $F_i=F_*$ also on a wait. Convexity
allows the two rational endpoints of each of three possible readiness
intervals. The maxima can even choose different prices independently.
Iterating the bound on squared product times $F$ and taking the limit
gives $\mathbb E W^2\le4$.

Pool $WH$ and $W$ over each contact shell and divide the two sums.
The table propagates empirical first-order errors through the ratios
and the resistance formula below. It keeps all 19 outcomes from a
given report together. The centred estimating equations have zero
conditional mean across reports. The error estimates are descriptive,
with no independence assumption between homes or exact confidence level.

## 1 · Why a visit predicts work

Use unit conductance on each of the 30 contacts. Write $R_k$ for
the effective resistance at contact distance $k$. With voltage 0 at
5 and 1 at $t$, the interior voltage is the chance of first reaching
$t$ from that home. The total current into 5 is the sum of its three
neighbour voltages, hence $3 f_t$. Thus $R_k=1/(3f_t)$. This uses the
ratio of expectations. Finite sample estimates need not be unbiased.

The [integer check](profile.py) verifies the entire resistance table

$$
R=(0,19/30,9/10,16/15,17/15,7/6).
$$

For the matrix $M_{ij}=R_{d(i,j)}$, all row sums agree and the
contact Laplacian satisfies $-LM/2=I-\mathbf1\mathbf1^T/20$.
Subtracting two columns gives the unit source and sink solution.
Since $d(i,0)+d(i,13)=5$, the zero-mean potential of a positive
pole at 13 and negative pole at 0 is

$$
U_k=(R_{5-k}-R_k)/2,\qquad k=d(i,13).
$$

The checker compares $U_{d(a,13)}-U_{d(b,13)}$ directly with every
measured contrast. The separate [loop check](../DIPOLE.md) explains
why this works on the equal mixture. Its mean circulation vanishes.
The [paper's cell calculation](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1473)
and [minimum-flow theorem](../../../../../Lean/Screen/DiscreteCoulombGreen.lean#L619)
motivate the argument. The matrix identity above checks this particular
20-home construction separately from the paper's 12-port cell.

## 2b · Which prediction survives the control?

A single written edge has the same divergence as a unit dipole across
its endpoints. The circulation-free current on that edge would have
magnitude $R_1=19/30$. The measured magnitude is 1. The difference
$11/30$ shows why the neutral history alone cannot predict the full
bill of an arbitrary source. The [two-pair measurement](../calorimeter/README.md)
uses additional face readings to remove circulation.

**OW-20 remains Partial.** The contact calculation predicts a
component of the measured work. Identifying a unit of conductance
with a physical coupling and measuring a far-field radius remain open.
The [held range tests](../RANGE_TEST.md) distinguish the resulting
profile from two point-source interpretations of the contact bearings.

~~~sh
python -B -m model.candidate_laws.duet.openwave.energy_clock.profile
~~~
