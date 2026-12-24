# Can a shared receiver calibration explain the delivered signs?

## 2a · Observer measurements

Homes 0 and 319 compare charged arrivals after settlement on Unison
Spindle and matched Unison Loom. The final law has not been found.
Use the [receiver design](DESIGN.md#can-an-arbitrary-calibration-of-the-receiving-station-imitate-transport)
through local report 48 or settlement. Keep the disclosed paths, pulses,
transfer, resets and analyser fixed. Use [unit-load training](learned.json),
constant angles only. The clipped incoming forecast aims the test.
Reverse uses the waiting forecast.

The [historical scores](receiver.json) are public. In wait, apparatus,
report, home and reverse order they are 7.307482, 5.792448, 1.916953,
1.511678, −0.128501 on Spindle and 3.055252, 2.772742, 0.768100,
−0.046222, −0.423296 on Loom. L2 seeds 474093 through 521093 by
1000 give a retrospective pilot only. The external NumPy example
spindle_envelope_pilot.py (SHA-256
`f13d43dd26dd8ac628c2fc25a0dea349c599591c7028b90eb6b6fc7976f062d5`)
checks synthetic cases in double precision. It supplies no measurements
or rounding guarantee. [Earlier support work](../two_turns.py) constrains
total angles. Here a common rate acts at each triplet turn.

Keep all five partitions across settlements. The primary tests use
wait, charge, crossings, receiver parity and report label together,
or wait and exact receiving home alone. They overlap without nesting.
Within each group allow one triplet rate x and one total doublet
phase z, both unrestricted on the circle. Use raw squared amplitudes.
For signed weights maximize over z analytically. With
T = sum a_j exp(−ijx) the support at x is the weighted diagonal
sum of |T|² + |c|² plus twice the modulus of the weighted sum
of conjugate(T)c. Bound interpolation at fixed z before taking
its maximum. Cover the wrap interval. Use outward ball arithmetic
from the stored binary settings and directions, including normalization.
Target total width 0.001. Retain wider bounds if the budget runs out.
This covers evaluation error alone.

Start Frank–Wolfe at the uniform average. Use feasible common atoms,
clipped least squares steps and one global normalization of the joined
residuals. Retain the mixture, upper dual gaps and distance brackets.
Compare with the [linear projection](receiver.py) under the same support.
Choose the larger lower predicted margin per test, keeping the projection
on ties. Zero directions cannot reject. Save design hashes before scoring.
Record both scores and losses. Keep the original linear controls separate.

Book a distinct replication only if one primary lower predicted margin
exceeds 2.146 and improves on its old direction by at least 0.10 on the
same comparison. Use no answers for this decision. Freeze implementation,
budgets and the first 48 unused L2 seeds from 900000093 by 1000 in a
separate commit before generation. No substitutions. Any missing pair
or unexplained provenance drift blocks completion.

For replication only, conditional independent binary sampling given
exogenous settings gives the one-sided Hoeffding cutoff
sqrt(log(10000)/2) per unit direction. Require the lower score above
that cutoff plus 0.000001. Ten tests cost at most 0.001 together.
Flag straddling intervals and audit any reverse rejection. Divide the
positive lower excess over the cutoff by the square root of the sign
count for a conditional lower bound on root mean square probability
error. Withhold inference if sampling fails. Mixtures obey the support
bound on means. Correlated signs require a separate sampling argument.

## 2b · Shared records

Authenticate both deliveries, manifests, repairs, fields and unique
appointments. Count each sign once. Flip both answer streams before
extraction and require identical selection and settings. Keep the laws
separate. A failure to reject leaves that alternative open. A convex
fit need not give one physical setting. The comparison supplies no
independent duration, proper time, geometry, particle identification,
unique law or OpenWave assessment.
