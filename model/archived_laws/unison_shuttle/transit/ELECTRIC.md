# Can a random decision reach another edge?

## 1 · Fixed comparison

Use the same four [L3 deliveries](PHASE.md) separately, at
receiver 0's seal and checked at 1279's. Each origin counts
$\pi/(6\log 3)$ per active write on its own clock. Align those
labels. The lengths and numbers of eligible contacts are known.
This is a follow-up. Freeze the reader before scoring.

At each $t\ge2$ take all odd-sum contacts that occur last at
both homes. Their signs $s_e$ are positive when the lower
address wins the spare. They are independent fair bits given
the past, the current posts and other contacts. A selected
home has no further appointment on this write. The winners
do not change consent on that write. An eligible contact
always leaves a discrepancy and guarantees $t+1$ on these
neutral spheres.

## 2a · Electric response

For $Y_j$ the opening average and $f_j$ the lower home's gain
use $H_j=Y_{j+1}-Y_j-f_j$. Use the opening errors alone.
Never use the guiding closes for a response. Six tests follow.

* **Direct.** At the source itself use $Y_{t+1}-Y_t$.
* **Same.** Use $H_t$ on the other edges specified below.
* **Next.** Use $H_{t+1}$ there.
* **Remote.** Use $H_{t+1}$ after shifting target edge
  addresses by half the number of edges in sorted corner-pair
  order, modulo that number. Exclude every edge containing
  any source corner. This checks a different address set.
* **Four** and **eight.** Use the sums of $H_{t+j}$ for
  $j=1,\ldots,h$ at $h=4,8$ on the same other edges.
  Include all changes to the field, including feedback.
  No assumption of purely magnetic transport after one step.

For source $e$ and each of its two corners $v$ retain target
edges $l$ containing $v$. Exclude every edge touching a home
of **any** eligible contact at this write, including after
the remote shift. With $r_{ev}$ the stored ring sense and
$m_v$ its length, weight a target by $-r_{ev}r_{lv}\,6/m_v$.
Keep the original weights under the address shift. Sum the
weighted responses to give $X_e$. Divide by 6 for all tests
except direct, which uses the unweighted source change divided
by 2.45. These scales set the bets only.

### Null and allowance

Test that at each start the joint response used in that test
would be identical across all choices of eligible signs,
holding prior observations, other randomness and measurement
errors fixed. For windows that can end early require this only
among choices giving complete windows. This tests a sharp
causal null on the corrected response under the named random
assignment. It permits common drift, repeated meters and shared
targets. A rejection of the joint null need not identify which
source changed which reading.

At each start let $S=\sum_e s_e X_e$ and $V=\sum_e X_e^2$.
Use a factor $\exp(\lambda S-\lambda^2V/2)$ for each fixed
$\lambda=\pm2^{-j}$, $j=1,\ldots,9$. Under the null, condition
on the other draws for this block. The exponential bound
$\cosh x\le e^{x^2/2}$ gives conditional expectation at most
one. For next, remote, four and eight, mix 1/16 cash into
each factor, using $1/16$ alone if the required final opening
is unavailable at a start with eligible signs. This is a lower
bound for the mixed factor for any common value of $X$ in
the complete alternatives. Use one when there are no sources.
A stop does not select completed bets.

For four and eight use a separate product for each start
residue modulo $h+1$, then mix the products equally. For
direct, same, next and remote use every start in one product.
Preassign all independent opening mean errors. Under the
[balance law](../circulation/SOURCES.md), subtracting $f_j$
leaves the ideal impulse fixed before the offers at $j$.
Thus at each new start the earlier next and remote factors
are already fixed. Their final opening errors can be shared.
Its availability depends on the current stop decision, which
is fixed before revealing this write's selected signs. For
the longer tests the next start may share the final opening
but none of its contact decisions enter a previous score.
Products of these conditional factors through stopping have
expectation at most one. Average equally over the 18 rates.
Use the threshold $24/0.01=2400$ across all six tests and
four settlements.

## 2b · Scope

A response at another edge belongs to its originating record
before the final survey. Receiver 0 can make this comparison
only after delivery. Timing means a delay of origin labels.
The test has no independent measurement of a light arrival,
physical distance, a gravitational response or a particle mass.

<!-- End of fixed comparison -->

## Results

**The electric openings distinguish the random choice at the
source on every history. They leave its spread to other edges
unresolved in these tests.** The entries below are natural
logarithms of the mixture values. The threshold is
$\log(2400)=7.7832$.

| L3 start | Eligible | Direct | Same | Next | Four | Eight | Remote |
|---|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 14,662 | 231.23 | −0.36 | −2.23 | −0.80 | −0.95 | −3.42 |
| 818010 | 3,234 | 78.28 | −0.62 | −2.66 | 0.68 | −2.05 | −3.61 |
| 919006 | 7,199 | 112.39 | −0.97 | −2.26 | −0.53 | −0.01 | −2.71 |
| 1020040 | 12,270 | 217.47 | −0.79 | −3.90 | 1.79 | −0.12 | −3.35 |

[All counts and scores](electric.json) · [Reader](electric.py)
· [Independent check](audit_electric.py) · [Controls](test_electric.py)

For the direct reading the ideal difference changes by one
when the lower address wins instead of losing. The preceding
field impulse is fixed at that comparison. The measured signed
changes average 0.481, 0.590, 0.476 and 0.512 in native units,
respectively, against the conditional expectation 0.5 for one
fresh choice. The stopping and hence the sample size can
depend on those choices. Only the sequential test above
determines the decision.

The next test has 85,182, 18,535, 41,670 and 71,147 uses
of outward target edges. A target can contribute to several
sources. Its reading can have a much smaller effect than
the unit change at the source. For a single changed coin,
the two central block phases at either incident corner
differ by $1/9$ and $-1/6$ up to orientation. With trace
magnitudes bounded by 3 and 2, the corresponding change in
$z=(2\Im A-3\Im B)/5$ is at most
$(6/9+6/6)/5=1/3$. An outward edge shares one such corner.
The [electric balance](../circulation/SOURCES.md) then bounds
its first change, after subtracting transfers, by $2/(3m)$,
at most 0.134. One difference of independent opening means
has error standard deviation $\sqrt{6}$. This upper bound
uses the calibrated central turn and carries no lower bound
on the response.

All four cumulative four-write signed sums are positive.
Overlapping windows can count the same future decisions
and meters. The residue mixtures do not resolve these sums
against the null. The [loop comparison](PHASE.md) tests a
different instrument.

Receiver 1279 reconstructs gains from the higher-address
contact words. It forms the incidence matrix using the
orientation of each lower triangle, contracts over shared
corners, and computes window sums from the two endpoint
openings. The largest absolute discrepancy across all
24 comparisons is below $4\times 10^{-12}$. The remote
control removes edges touching source homes both before and
after the shift. Synthetic checks exercise both response
signs, flat readings, exclusions and stopping. No synthetic
record enters the table.

From the repository root use the four archive directories in
the order above.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.electric" "$@"
python -m "$p.audit_electric" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_electric.py
~~~
