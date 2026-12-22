# Does the five-station chart predict further readings on those clocks?

**1 · Inputs.** Use the six-anchor search's first five-station
patch on L3-818010. Keep exactly homes 0, 654, 572, 1204,
1019 in this order. The selected patch uses labels 93, 100
and 107. The selection already used paths around 100.
Use the same stations on 717002, 919006, 1020040. Compare
at origin labels 100, 200, 300, 400 on all four histories.
Each label is one write on the local reference at
$\pi/(6\log3)$. Receiver 0 reads its delivered survey at
seal. Check at 1279. No global clock or pulse is observed.

**2b · Independent lags.** Take each preceding close through
the actual bidirectional appointments in order. Also allow
one parallel hop from the preceding close to any new close
sharing a corner, without forwarding this extra information
within the write. Use 21 writes each way. Report a missing
threshold if the window is insufficient. For each ordered
pair $i\to j$ at label $t$ use two observations.

* $F_{ij}$ is the first positive $f$ with a route from
  $(i,t)$ to $(j,t+f)$.
* $P_{ij}$ is the least positive $p$ with a route from
  $(i,t-p)$ to $(j,t)$.

The earlier route starts at the sender, the later route ends
at the receiver. They concern the same direction. Use the
forward thresholds to predict the backward thresholds under
fixed distances and equal clock rates, with arbitrary offsets.
Retain all discrepancies. Compare the four labels to test
the same fixed chart through a history.

**2a · Which clock conversions?** Suppose that each station
has a fixed comoving position. Travel without delay in a
single optical metric takes a fixed positive optical interval
per ordered pair, and the first reachable event is exactly
the first admitted close. Allow arbitrary stationary clock
rates and offsets in a common proper time. Ask whether one
nondecreasing scale factor is possible, including constant.
Repeat for nonincreasing. For each rate ratio bound use all
observed thresholds and retain an explicit inconsistent
cycle if found. Report both per label and for all labels
in the same survey together. State the bound on variable
conversions actually needed for such a cycle to be avoided.

**2b · Spatial control.** Under equal rates and static
Euclidean ranges the sum of two opposite forward lags
places twice each distance between that sum minus two and
the sum. For each set of four containing 0 test all 64
vertices of the resulting squared-distance box. Give a
sufficient test for forced three-dimensional spatial span
if all vertices have positive definite Gram matrices.
Use the midpoint of the intervals for a separate constructive
test. At home 0 take home 1 on the first axis, home 2 in
the first two coordinates and the final two on either
side. Withhold the range between the final two. Keep both
reflection possibilities and any construction failures.
Test the two predicted ranges against the withheld interval
and the later label observations. This is a test of distances
derived from order. It does not turn a route into a measured
null flight.
