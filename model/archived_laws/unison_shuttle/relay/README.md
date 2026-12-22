# A pair disappears. Does its route change a third charge?

**Yes, in these controlled Shuttle comparisons.** On each
of eight starts a vacancy and a double cancel by two possible
routes. Both leave the same loads everywhere. Later, the
recorded field changes the appointment order. A different
charge can then go to a different home.

[Plan](PLAN.md) · [Settings](settings.json) · [Measurements](result.json)
· [Single receiver](loops.json) · [Original files](sample/manifest.json)
· [Delivery seals](sample/receipts.json)

## 1 · Prepare the two routes

The [selector](prepare.py) takes the first eligible ring in each
unmodified pilot, breaking ties by corner. Start after write one,
since its opening differences also prepare the links. There is
one double and one vacancy on the ring. Every outside home
meeting it is then single. Exchange the two opening reports at
specified contacts on this write only. This controls the winner
whenever the split is odd. The two experiments send current
between the pair along complementary arcs. The charge can move
from either end until the opposite charges meet.

Start each run from the original random initialization. No
external field is imposed. Every contact still executes the
same repair and every run continues until settlement. These
[controlled openings](run.py) are experimental operations.
Each branch has an actual record. A third run exchanges the
reports at one extra even split in A. All loads, orders, currents,
loop reports and closing readings stay unchanged in this control.
The changed port turn can affect hand observations. Four active
signs change across three controls.

The [independent path check](test_paths.py) verifies the opening
exchanges, exactly one opposite meeting inside, unchanged exterior
transfers, no flow across the boundary and single final loads
on the ring. All post-release comparison signs are matched
on the common active interval. The hand has no return path to
the transfers. The only way for the differing currents to change
later transactions at equal loads is through the field and the
previous closing reports.

## 2a · The first subsequent differences

Homes 0 and 319 unpack identical active records within each
run. Use the origin's own active writes with reference modular
increment $\pi/(6\log 3)$. These are retrospective comparisons.
No observer receives the other experiment.

| Start | Cancellation | Order | Transfer and end load | Last active A / B |
|---|---:|---:|---:|---:|
| 114093 | 2 | 4 | 12 | 24 / 40 |
| 115093 | 2 | 8 | 17 | 69 / 55 |
| 116093 | 7 | 13 | 13 | 29 / 29 |
| 117093 | 2 | 13 | 14 | 141 / 133 |
| 118093 | 3 | 5 | 7 | 87 / 145 |
| 119093 | 2 | 9 | 15 | 170 / 327 |
| 120093 | 8 | 11 | 17 | 145 / 65 |
| 121093 | 2 | 11 | 11 | 90 / 63 |

At release the [field difference](read.py) is exactly the signed
ring current to measurement precision. It has zero divergence.
The following loop reports change. With all ring loads single
the changed closes multiply a zero entering difference in the
very next order. That order must agree. The earliest possible
change is two writes after release. The paired records obey
this bound and the [electric balance](../../unison_loom/BALANCE.md)
to maximum absolute error below $3\times10^{-14}$ with shared
detector errors. This cancellation of noise is available only
to the external comparison.

On each start the first changed transfer includes an edge
with both endpoints outside the source ring. The [conditional
forecast](../RESPONSE.md) already differs by 0.0625 to 0.25
in the strongest edge mean on the first changed order.
An edge gain lies between −1 and 1. Hence its conditional
distributions have total variation distance at least half
the absolute difference of means. This concerns the two
actual prior records at that write. It is not an average
response to release over all future noise.

### Follow one double from its first observation

On L2-117093 the pair at 281 and 128 cancels on write 2.
Follow the double from 60 only through single partners.
Both ends of all 40 appointments are outside the source
ring. Its first 39 contacts agree. On write 14 it stays at
53 when it meets 55. Both remaining comparison signs favour
leaving 53. [The preceding scores](turn.json) on the two
remaining edges explain what happens next.

| Preparation | Priority to 134 | Priority to 61 | First recipient | Mean gain at 53 on edge to 134 |
|---|---:|---:|---:|---:|
| A | −1.69706 | −1.73114 | 134 | −0.246094 |
| B | −1.69929 | −1.65247 | 61 | −0.123047 |
| Even control | −1.69706 | −1.73114 | 134 | −0.246094 |

The means average over fresh signs before write 14 with the
observed priorities. The actual recipient follows from the
[finite two-contact calculation](../Order.lean) once the
reported hold and the two willing single recipients are known.
The active hand readings at 53, 134 and 61 are respectively
(−, −, unread) and (−, unread, −).

This is a selected example. Before drawing the two closing
errors on 13, the fitted instrument gives only a small change
in the probability of 134 preceding 61. The conditional mean
field difference divided by $\sqrt6$ gives the argument of
the normal cumulative probability, 0.21785 in A and 0.20825
in B. The [calculation](turn.py) uses the actual earlier
transfers and opening contrasts. These are probabilities of
order, not of final arrival.

Across all eight starts, seven tracks on six starts can be
followed through the entire first differing write with only
outside single partners and different final homes. Both
settings move the charge in all seven. Five tracks on four
starts meet this test from release onward. Two tracks on
two starts meet it from initialization. We never carry
identity through a collision.

## 2b · What one receiver can infer

Hide the release transfers on the ring. Given zero boundary
flow and the specified endpoint loads, the only possible
ring currents are the two arcs. Any difference is an integer
circulation $k$. In the direction of A the two portions
carry $1+k$ and $k$. The [unit transfer bound](../Order.lean) leaves only
$k=0,-1$. The time order may further restrict these choices.
The paired test verifies both paths by execution.

* [Linear test](READ_PLAN.md). Write $Y$ for each following
  opening average and use the terminal close on the final cut.
  Take first differences from zero and add the measured loop
  correction. Subtract known transfers with B inserted at
  release. The mean is the hidden coefficient times A minus B
  at release. Solve with the [instrument covariance](../cycles/METHOD.md).
  The target coefficients zero and one are separated by
  only 1.17 to 1.36 detector errors.
* [Nonlinear test](LOOP_PLAN.md). The [reader](loops.py) uses
  the initial opening differences for the first link turns and
  advances the actual link equation twice. It substitutes each
  proposed release current, keeping all other measured currents
  as inputs. At each of the next twenty writes it predicts
  the four loop readings per corner and opening average per
  edge **before** using that write's gain. The two meter errors
  are independent of the signs and closes that select later
  transfers. Every component has variance three.
  No seed, hidden link array, active close, hand outcome or
  path label enters either forecast.

For meter vector $y$ and means $a,b$, put
$g=\|a-b\|/\sqrt3$. The signed score is
$(a-b)\cdot(y-(a+b)/2)/(3g)$. Conditional on the input
currents under either hypothesis, the ideal error has unit
variance and the expected score is $+g/2$ or $-g/2$. The
score times $g$ compares the two conditional meter likelihoods.
It excludes the odds of the paths and of the supplied transfers.

All 16 scores favour the recorded route by at least 5.68
standard errors from the decision boundary. The smallest
expected distance is 6.42. Omitting every meter touching
a source home leaves 13 of 16 over five. The central loop
alone clears five in none. Stopping with the meters on the
first different transfer gives three over five, with none
expected over five. That cutoff uses the other arm and is
a paired control. Three unmodified pilots already realized
exactly one setting each. These are duplicate measurements.
The [independent forecast](test_loops.py) and moving every
initial contrast one floating spacing give the same decisions.

The absolute residual probabilities for the recorded path
are low on 121093 and 119093, about 0.0054 and 0.0112.
Their matched arms share the same errors. See the [fresh
test and shorter-path control](../quiet/README.md). This
reading tests a persistent field response. It cannot
distinguish the [three-dimensional interpretation](../current/README.md)
from an interaction on a network.
