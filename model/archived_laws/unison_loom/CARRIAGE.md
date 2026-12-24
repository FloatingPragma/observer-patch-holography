# Can a crossing serve as a moving clock?

**2a · Clock readings.** In 4,177 single-crossing signs and 176
stay-home signs the data allow at most a **16.1% common reduction**
of the terminal phase at the stated 95% level, under the transport
calibration. This limits an assumed common time dilation. No
velocity or positive dilation has been measured.

**2b · Ranges.** A stronger geometric test fails on each of the
four larger spheres. At the [inferred field speed](CONE.md) a
signal cannot make every recorded single crossing in one write
if each home has one fixed location in its own chart triangle.
This result allows all choices of location inside each closed
triangle. It concerns a proposed identification of the endpoints
with physical stations. It is consistent with a transfer being
a record operation and with the [smooth field reading](RELATIVITY.md).

[Plan](CARRIAGE_PLAN.md) · [Reader](carriage.py) · [Measured paths and bounds](carriage.json)
· [Independent local checks](test_carriage.py) · [Clock requirements](RELATIVISTIC_CLOCK.md)

## Which hands?

**1 · Preparation.** Use the four fully settled L2 deliveries to
homes 0 and 319, retaining their own contact order. A transfer
of a solitary discrepancy exchanges hands. Read the sequence
from the paired before and after loads. At every crossing both
ends trigger a measurement and reset at the end of the write.
The final holder may differ from the initial one. Each hand
that crosses is measured by the end of that same write.

Keep signs through write 24 from paths with zero or one crossing.
Let a be the age in local writes since preparation or last reset.
For a hand that stayed, predict phase \(a\theta\). For a single
crossing, use \((a-1)\theta+\varphi\). The doublet phase
commutes with the block-preserving turns and carriage. Thus this
test would see the same total if the extra phase were spread over
the final write. Only the integrated phase can be tested. Of the
single crossings 2,120 also have preceding stationary writes.

Use the [calibrated sign probabilities](CLOCK_FIT.md).
The reference Q uses only the L1 estimate of 0.52534 radians
per write. Retain hypotheses whose log likelihood is at least
\(\log Q-\log 20\). Conditional on the design the expectation
of the reference-to-hypothesis ratio under the hypothesis is
at most one, giving 95% coverage. Allow
\(0\le\varphi\le\theta\le2\pi\). This is a common clock class
on one winding branch. Zero phase at both clocks is included
in the search, with ratio left undefined at that point.

| L2 sample | Signs | Single crossings | Lower bound on φ/θ | Upper bound on v/c if inertial |
|---|---:|---:|---:|---:|
| First 24 writes | 4,353 | 4,177 | 0.8394 | 0.5434 |
| Without 6093 | 3,250 | 3,116 | 0.8085 | 0.5884 |
| First write alone | 500 | 437 | 0.0771 | 0.9971 |

These are separate, overlapping comparisons. The first-write
check needs no evolved links. Its weak result matters. The
stronger bound requires the calibrated link transport. The last
column assumes an otherwise identical reference moving at one
fixed speed for the entire last write, with
\(\varphi/\theta=\sqrt{1-v^2/c^2}\). Changing frequency instead
of duration can produce identical readings.

**Interval computation.** For each sign probability \(p_i\) at
a rectangle centre let \(a_i\) contain its two exposure counts.
For half-widths r set \(w_i=a_i\cdot r\). With interference
amplitude \(B_i\), the second phase derivative has magnitude
bounded by \(|B_i|\). The tangent inequality for log and Taylor's
formula bound the log likelihood above by its central value plus
\[
 |\nabla\log L|\cdot r+\tfrac12\sum_i |B_i|w_i^2/p_i .
\]
A second bound uses \(p_i+|B_i|w_i\) capped at the maximum for
that sign. Bisect the two coordinates together, visiting boxes
in order of their smallest possible ratio. Discard only with an
upper bound below the cutoff, retaining a numerical margin of
\(10^{-7}\) nats. At depth 13 return the first surviving lower
bound. These calculations use floating point.

## A finite obstruction that does not need the sign fit

The centre-to-centre distance across one small equilateral edge
of length Δ is \(\Delta/\sqrt3\). The nominal polyhedral field
travels \(0.400527\Delta\) per write. Starting at the centres
would require at least **1.441 times** that speed. A two-write
journey could cover that distance, but the hand is read and reset
within the crossing write.

**Follow-up allowing arbitrary positions.** Take neighboring homes
i and j. Let u and v be the corners opposite their common edge.
Let \(\lambda_u,\lambda_v\) be their piecewise linear nodal
functions on the surface, equal to one at the named vertex and
zero at all others. No triangle contains u and v together, checked
for every adjacent pair. Hence
\(F=(\sqrt3\Delta/2)(\lambda_u-\lambda_v)\) has gradient norm at
most one on each triangle. The intrinsic distance between arbitrary
points \(x_i,x_j\) in the two closed triangles satisfies
\[
 d(x_i,x_j)\ge |F(x_i)-F(x_j)|
 =(\sqrt3\Delta/2)(\lambda_u(x_i)+\lambda_v(x_j)).
\]

Count an edge once if the records show at least one single crossing
on it. At a home with all three edges covered, the three barycentric
terms sum to one. For any set of N such homes whose incident edges
number E, summing the inequalities proves that at least one recorded
distance is at least \(\sqrt3\Delta N/(2E)\). This argument uses
the same location for a home across its comparisons. It does not
require the different crossings to happen at one time.

| Settlement | N through write 24 | E | Lower bound in Δ | Using all active writes |
|---|---:|---:|---:|---:|
| L2-6093 | 161 | 314 | 0.4440 | 0.5339 |
| L2-7093 | 166 | 338 | 0.4253 | 0.4948 |
| L2-8093 | 154 | 321 | 0.4154 | 0.5127 |
| L2-9093 | 156 | 296 | 0.4564 | 0.4894 |

**Small witness.** In L2-6093 use the five homes around corner 2.
The following are real [active contacts](carriage.json) with
exactly one crossing for the indicated transported hand. The
three entries are local write, origin and receiving home.

~~~text
 9 123 120       10 256 120       11 120 276        7 187 184       10 196 184
20 184 256        1 199 196       10 276 196       11 259 256       16 279 276
~~~

All three edges at each of 120, 184, 196, 256 and 276 occur.
Five homes and ten edges force a distance of at least
\(\sqrt3\Delta/4=0.433012\ldots\Delta\). The same bound has
a corner witness in each settlement. The independent test
reads only the source's first exchange and the receiver's
last exchange in that write. No hand probabilities, private
variables or inferred ranges enter that check.

The mismatch excludes one clock and location dictionary.
Extended detectors, comparison at a shared edge, a different
elapsed time or propagation of a collective signal need their
own calibration. No boost relation follows from this transfer.
