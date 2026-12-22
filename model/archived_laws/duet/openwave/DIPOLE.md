# Does a moving source leave a potential?

A second detector now reads the [same profile from visits](energy_clock/PROFILE.md)
on one free history with three spare halves. It uses no timed durations.
The direct 0–1 cancellation tests the need to account for circulation.

## Prediction fixed before reading the probe

Use the six shortest sequences of transfers from 0 to its opposite
home 13. Count each route once. Test whether the conditioned source
lottery itself assigns these weights. With one positive source at 0,
predict a positive pole at 13 and an equal negative pole at 0.
Predict the differences from [the integrated reserve pulse](GREEN.md)
before using any probe work. If the comparison is a potential,
every closed loop of **mean** differences must sum to zero.

Make two fresh preparations per edge. Reverse the sign of the probe
without changing the source route. Record the total payment by both
partners in the last transfer. Verify it independently with the
new holder's next readiness probability. Use a surviving source,
a source that disappears at 13 and a sign prepared at 13 from the
start. Test single routes and shorter source separations separately.

## 2a · What the receivers agree on

**The six-route mean is a potential. Each individual route leaves
circulation.** The work comparison on the 27 contacts away from 13
is unchanged if the source disappears at 13. A sign placed at 13
from the outset gives zero contrast on every one of those contacts.
The potential describes a recorded displacement with a compensating
opening pole. It cannot identify a particle by its final location.

[Calculation](dipole.py) · [Receipt](dipole.json) · [Range test](RANGE_TEST.md).
Run `python -m model.candidate_laws.duet.openwave.dipole` from the repository root.
These are probabilities and payments on specified branches of the
native comparison instrument. Some complete branches have probability
below $10^{-32}$. No finite sample of such rare events is claimed.

| Distance from 13 in contacts | Prediction from a separate pulse | Normalized work potential |
| ---: | ---: | ---: |
| 0 | 0.583333333334 | 7/12 |
| 1 | 0.250000000000 | 1/4 |
| 2 | 0.083333333332 | 1/12 |
| 3 | −0.083333333332 | −1/12 |
| 4 | −0.250000000000 | −1/4 |
| 5 | −0.583333333334 | −7/12 |

The prediction uses the [2,048 holder marks](GREEN.md) of an
independent diffusing half-unit. Write $H_r$ for the expected
excess count at 0 for a launch at 0 over one at contact distance $r$.
With $p=\exp[-\beta(3-\gamma)]$, the prediction is
$p(H_{5-r}-H_r)/39$. The clock factor was fixed by the empty
receiver's readiness. The prediction uses no probe payments.
Rounding the counts and truncating the series together change the
six comparisons by less than $10^{-11}$.

## 1 · Which histories enter the comparison?

Give all 20 homes reserve 19, hand $e_4$ and blank edges. The source
is a double at 0. All other loads are single in the source-only run.
On each shortest route retain the next required moving question at
each participating home through its last part in that route. Sum
over all work and phase replies of the singles left behind. The next
source hand stays in the upper doublet, each new partner is fresh
and no departed hand re-enters. After $k$ moves their two prices
are $19-k/2$ and $19$. Local readiness therefore contributes
$\exp[\beta(2\gamma-38+k/2)]$ to transfer $k+1$.

At each step require the next proposal touching **any** still
participating home to be the specified oriented load question.
Unrelated offers can be summed out. The probabilities to touch
the successive sets are $59/120,101/240,7/20,67/240,5/24$ for
all six routes. The oriented setting contributes $13/1200$
divided by the relevant touch probability. Multiplying gives
$1.73154\times10^{-12}$ per route. Distinct paths disagree on
the first differing sender's next question, so the six events are
disjoint. Conditioned on their union, each has probability $1/6$.

**Probe trials.** Use those source-only weights to combine separate
measurements, one per route, probe sign and tested contact. Selecting
a particular probe record has its own probability. Counting successful
probe records without this stratification would change the weights.

* In the cancellation arm also put a vacancy at 13. In the surviving
  arm leave a single there. In the stationary control start a double
  at 13 and leave 0 single. Put the probe $t=\pm1$ at the lowest
  numbered neighbour of 13 outside the source path.
* Match the successive transfers from 0, where present. At each new
  single retain work answer 3 and phase answer 4. At the final
  strict comparison retain both singles' replies. Match a load
  question between 13 and the probe home with **both waiting**.
  This connects the two histories without advancing either local
  ready clock. Each successful exchange adds a tick at both ends.
* On a fresh history for every reading, bring the probe by a shortest
  allowed path to the lower endpoint $i$ of the contact $i,j$.
  Break ties by increasing home number. Avoid that contact, and avoid
  home 13 unless the test itself touches it. The source route can
  have crossed the test edge. The probe approach cannot. Both test
  endpoints are retained through the test, so an unrecorded face
  repair cannot change the measured edge.
* Use an odd transfer from $i$ to $j$. The cancellation arm admits
  all 30 tests, the other two arms 27 each. The receipt gives both
  work readings in order $(-,+)$ on each of the 30 edges. All 1,008
  branches have positive weight. The two signs use the same local
  tick counts. The question with both waiting is the only retained
  question without a tick.

## 2a · Two ways to measure the work

Sum the two participants' price losses at the final transfer to
obtain $W_t$. As a separate check, let $p_i$ be the incoming ready
probability of the holder **before selecting a success**, including
waits in its denominator. Given the transfer, take $p_j$ on the new
holder's very next question, again including waits. The sign carries
its upper hand and its price less half the work. Hence
$2\log(p_j/p_i)/\beta=W_t$. The largest discrepancy is below
$3.1\times10^{-14}$ work units. Branch weights stop at the transfer.

The [odd step](FIELD.md) costs $W_t=1-2te_{ij}$ in the stated
orientation. Reconstruct $c_{ij}=(W_- - W_+)/4$ **from prices**.
The common unit cancels. For the mean $\bar c$ the checks give

$$
D\bar c=\delta_{13}-\delta_0,\qquad C^\mathsf T\bar c=0 .
$$

Here $D$ reports net outward flow at each address and $C$ lists the
oriented pentagons. Integrating $\bar c_{ij}=U_i-U_j$ and checking
every other edge gives the table after setting the mean to zero.
The sign-dependent part of the mean work on a positive probe is
$2(U_j-U_i)$. A single route has squared edge cost 5. The squared
norm of the **mean** is only $7/6$.

## 2b · When the potential fails

For a shorter displacement from 0, form a matrix with one column per
shortest path and one row per oriented face. Its entries are the
loop sums of the signed edge records. A normalized mixture must lie
in the kernel to give a potential. The following exact controls use
the transfer rule, without further samples.

| End | Length | Paths | Rank | Largest absolute loop sum for equal weights |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 | 1 |
| 2 | 2 | 1 | 1 | 2 |
| 9 | 3 | 1 | 1 | 2 |
| 18 | 4 | 2 | 2 | 1 |
| 13 | 5 | 6 | 5 | 0 |

Each individual path is stable against the face rule. Only the last
example admits a potential from shortest paths, and there the equal
weights are forced. The [two-route comparison](EQUAL_RANGE.md) shows
the consequence of ignoring the route with the same final address.

**OW-20.** This establishes signed work and a finite graph potential
on a conditioned preparation. The [held comparisons](RANGE_TEST.md)
miss both proposed point-source profiles. The charge standard, physical
rulers, radial limit and independent strength remain open. The result
does not set the current on the [travelling hand](CARRIED_CURRENT.md).
