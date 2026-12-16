# What does one count buy?

[Observers and results](README.md) · [Clock](clock.py) ·
[Electric field](FIELD.md) · [Credit switch](../../interchange/reserve.py) ·
[Checks](test_bulk.py) · [Algebra](Bulk.lean)

## A unitary comparison

Use the [three currents](../current/LAW.md) of the charged
tag on every full star. Hold the lower on the first plane
and the neutral marker on the second. Let J collect the
kinetic rows, including their orthogonal residual. Separate
the electric minimum F from T = J†J. Use weights w equal
to π/64 times the neutral multiplicities (3,1,1) even
when varying the capacities of the electric field.
Their second moment is C I with C = 3π/32.

The scalar difference bill is at most 2 Σw times input
norm squared by the triangle inequality on each directed
edge. Combining three components increases this by at most
a factor of three by Cauchy. Use Λ = 6 Σw, B = J/√Λ,
and the same bound on a release with neutral markers and
no field. In the incoming and outgoing spaces set

    W = [ √(I−B†B)    −B†       ]
        [ B           √(I−BB†)  ],
    U = diag(exp(−iF),exp(iF)) W.

Singular vectors give two-dimensional rotations and
identity on unmatched null directions. The positive roots
make W unitary. Opposite dwell phases cancel the off-diagonal
blocks of (U+U†)/2. Define the paid generator to be the
principal arccosine of its incoming block. At work t it gives

    E = acos(cos F √(1−t/Λ)).

Use exp(−iE) per matched count, including in the angular
experiment. The construction supplies this spectral
operation. Iterating U with its ports unobserved would be
a different process. The reverse phase on a work port
is a command and carries no negative physical price.
Book F to the field and the nonnegative E−F to motion.
The square roots, clock normalization and minimum adjustment
are design inputs. This construction supplies no bounded
range implementation of the functional calculus.

At zero applied phase the three first moments commute
and are skew Hermitian. Their mixed products cancel.
For a plane release of pitch k both tag columns have

    t(k) = Σ w (1−cos(k·Δx)),
    v(k) = ∇t(k) cot E(k) / (2(Λ−t(k))).

The neutral small-pitch speed squared is u²=C/(2Λ)=1/48.
For the charged release the Hessian at zero is u² cot F
times identity. Thus u² divided by the curvature is tan F
in energy units. The rest-price times curvature divided
by u² is F cot F, about .9999714 at L=4096. The deviation
from one is real. It passes the one percent test without
establishing exact continuum dispersion. The controls
keep the neutral calibration. Adding F directly to t
gives .13094, halving the charged transfer amplitude gives
.24999, and adding .01 to the final charged generator gives
2.07965. This last change leaves all moving differences
unchanged. The [checks](test_bulk.py) also compare the
first three curvatures by finite differences.

## Moving fringes

Compare the zero mode with the mode at k in the same charge
sector. Start with coefficients (1,i)/√2. After T counts
read a booking x and accept with probability
(1+cos(k·x))/2. Both first and second harmonics average
to zero on the specified grid. The mean is

    1/2 + sin(Tδ)/4,     δ = E(k)−E(0).

Use pitch q = 4π/L along Y. Read the neutral angle ω after
L/2 counts and the charged increment δ after L²/256.
For the two laws and periods the stops are in the first
lobe independently of the fitted result. Indeed
t/Λ ≤ |k|²/48 by the second moment. Use
ω = asin √(t/Λ) and
δ ≤ (1−cos ω)/sin F by integrating sin from F to F+δ.
The [exit bounds](FIELD.md) give Tω < .91 and Tδ < .94
at the respective stops. The reserved direction
q(2/√3,1,2) uses L²/2048 and gives Tδ < .75. Its integer
harmonics are (3,−1,3) on (h,l,r). The Y trial uses
(1,1,1). The pulse law for this mixed direction uses
the neutral stencil without its charged observation.

Inside 0 < δ < ω < π/2, cosine addition gives

    tan F = (cos δ − cos ω)/sin δ.

The right side increases with ω and decreases with δ.
Invert the endpoints. Predict the mixed increment by
substitution in E(k)−F, decreasing in F since
sin F cos ω ≤ sin E. Only after inversion compare with
the absolute readings. The motion test can estimate a
standing price because it assumes this clock couples that
price to propagation. Arbitrary common offsets are invisible.

## Absolute readings and controller

For a uniform release the field amplitudes are the
oriented minimum flows times √κ with a factor 1/√2
if listing both directions. The rectangular meter takes
each booking to those outputs with its own address.
The squared norm on every column is F. For a held dipole
use the corresponding difference of flows. Drive input
and outputs with the Hermitian off-diagonal completion
of this meter. A column with bill f transfers with
probability sin²(T√f). This follows by restriction to
the input and normalized output. The [network checks](electric.py)
also evolve full output rows for periods 4 and 8.
The gain is supplied independently of the motion pulses.
At two counts invert p to (asin √p / 2)². At four counts
predict 4p(1−p) from the two-count interval. The price
bounds F ≤ 13/96 and P ≤ 1/6 put both two-count probes
inside the first lobe.

For a separate work comparison prepare an empty register
or the two opposite zero modes on separate copies. Send
1/L³ across each of L³ single-contact bridges, oriented
with the return. Fixed bridge flow gives the uniform
return on each copy. Its total price is κ/(2L³). Each
copy pays F independently. This fixes the bridge currents
externally. Free redistribution between the copies could
change the answer. At total credit R a reversible switch
loads the two modes and leaves R−2F−κ/(2L³) or retains
the empty input with a refusal. Reverse on the admitted
pair. Use twice each endpoint from motion plus the
bridge price. Low refuses and high admits both directions.
Increasing both individual prices by twice the interval
width blocks high too. Opposite shifts leave this entire
pair test invariant. Single-price equality uses the dual
construction and the separate standing detector.

For the absolute phase check supply a coherent reference
and balance the blank and paid pair for 32 counts. Cancel
the known bridge phase and undo preparation with the
external supply restoring the debit coherently. A quarter
turn on one arm gives (1+sin(64F))/2. This equals the
64-count single-column expression in the calculation.
The estimate from motion predicts this frequency without
using it to resolve aliases. A phase reference and
erasure of work records are additional apparatus. Keeping
orthogonal credit records would remove the interference.
The fixed-credit switch by itself supplies no such phase.

Each home, length and route rule uses nine independent
synthetic binomial samples of 2³⁰ trials per setting.
Count every failure in the denominator. The two-sided
Hoeffding radius for risk .00025 is .000064692 rounded up.
The union risk over 72 samples is at most .018. This covers
the sampling model for the clocks and three dipoles.
The [angular comparisons](TURN.md) are exact-probability
calculations evaluated numerically. Neither uncertainty
includes apparatus systematics or transfer to a physical
clock.
