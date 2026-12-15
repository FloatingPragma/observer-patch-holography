# How do the receivers infer the rest parameter?

## Two charged kinetic shifts

Begin with no moving stocks. Starting with only the outer contacts
active, turn up both creation terms together over 8192 whole counts.
At step j multiply their common strength by the regularized beta
integral I(j/8192,9,5). This supplied slow ramp was chosen to reduce
unwanted excitations in the simulations. It uses no target particle
price. The [preparation](reference.py) sums the expectation of the
change in the generator at each step. The apparatus receives
1.234147 units at zero field and 1.311577 at −1. The input empty
word has zero mean at the initial setting.

Let P project onto the final occupied complementary columns.
The sum of their squared components in the positive subspace
bounds the probability that a positive mode is occupied. The
square root is below 2 × 10⁻⁸ on both four-receiver preparations.
The same ramp over just 256 steps fails this bound. This uses
a spectrum audit after preparation. Nothing selects a branch
by reading its hidden eigenvalue.

Offer a normalized A orbital y from C's store. Its probability
of admission is Z = ‖(I−P)y‖². On success the added column is
(I−P)y/√Z. On refusal the occupied projection replaces Py/‖Py‖
by y. This follows by choosing Py as the direction of the first
occupied column and expanding the occupied product in y and its
orthogonal complement. The work record gives the added energy
and the probability-weighted change on refusal separately.
The donor remains parked on refusal. On a localized offer the
full probability of both preparation and admission is .12786
at zero field and .12196 at −1. The mean switch cost per offer
is .32516 and .30841 respectively.

Offer equal amplitudes at zero pitch and p. On successful launches
A compares the same two ports with four relative signs 1, −1, i
and −i. A pair of opposite signs gives the real or imaginary
component of the interference. The stationary occupied background
is diagonal in pitch, so its contribution cancels. Projection onto
the positive branch gives a real positive initial contrast and
a phase −δt, with δ = E(p)−m. There is no B detector in this fit.

The finite preparation error in each rate is bounded by 10⁻⁶.
Indeed the projection error is at most the positive leakage norm
plus the orthogonality drift of the prepared columns. Normalizing
the projected offer costs at most twice this divided by the smaller
accepted norm. On the two-receiver test, normalizing a successful
addition to the prepared many-body reference has the same bound
using its vector error after alignment. Both norms exceed .49.
Unitary evolution preserves these bounds. The quoted allowance
includes numerical rounding in these finite calculations.

At p = π/2 and π let the measured differences be a and b. From
the [squared identity](RELEASE.md),

    a² + 2am = 2κ²,   b² + 2bm = 4κ²,
    m = (b²−2a²)/(4a−2b).

The reader checks positive numerator and denominator throughout
the fitted rectangle. At zero field a is .313012891 to .313012895
and b is .457820584 to .457820588. Eliminating κ assumes the
stated dispersion. The following comparison tests that assumption
away from the two fitted ports.

## A shorter guide

The [forecast](forecast.py) uses these shifts and the separate
[phase dial](../native_pairs/clocks.py). An electric hold gives a
phase measured between a changed link and an idle reference.
Multiply the translated creation amplitude by exp(−iθ), using
9 or 23 holds. The two ports at 0 and π then have squared energies
m²+4κ² sin²(θ/2) and m²+4κ² cos²(θ/2).

The [two-receiver replay](twist.py) evolves a physical empty word
under the programmed ramp, then offers a coherent superposition
of the two A ports. It works with 70 neutral and 56 charged words.
The ramp uses the common reachable subspace of its two generators,
checking the residual and final overlap on the full neutral matrix.
The A measurements include the entire charged sector. No fitted
matrix element enters that replay.

| f | Holds | Predicted difference | Measured difference |
| ---: | ---: | ---: | ---: |
| 0 | 9 | .420489208 to .420489264 | .420489233 to .420489238 |
| 0 | 23 | .312161150 to .312161220 | .312161181 to .312161186 |
| −1 | 9 | .429604791 to .429604839 | .429604812 to .429604817 |
| −1 | 23 | .315202004 to .315202069 | .315202032 to .315202037 |

## Launch before the reference settles

On the initially empty guide the same [charged comparison](fringe.py)
has two lines. Its complex difference is

    z(t) = exp(imt) [cos(Et) − i(m/E) sin(Et)].

For offset s = 3 form z(t)z(t+2s)−z(t+s)². Expanding the two
exponentials gives a constant times exp(2imt). The reader requires
a resolved magnitude compatible with one constant. A rate allowance
ε gives complex error r = 2√2 ε and determinant error 4r+2r².
A disk with radius R smaller than its centre magnitude L allows
an angle error asin(R/L). Compare the phase with that at zero
and retain the only winding consistent with the earlier interval.

The [occupation test](motion.py) subtracts the matching blank A
reading from the loaded one at each moving port. The difference
is 1−(1−m²/E²) sin²(Et). The [triple reader](../native_pairs/frequency.py)
recovers E from returns at 0, 1, 2 and triples centred on powers
of four. Twice the first squared E minus the second gives m².
The [local replay](receivers.py) uses the fitted m and κ at
receiver zero after 2, 5, 17 and 53 counts. The generator error
is bounded by the m radius plus twice the κ radius. A projector
rate error is at most twice the count times this norm, plus 10⁻⁷.
A direct many-word propagation agrees with the reduced local
calculation to within 10⁻⁹. Omitting either the signed exchange,
the tip source or the double flag moves at least one rate by .06.

## Switching the source

Use the uniform mode and hold the electric phase for six dial
increments of either sign. During a [pulse](pulse.py) the creation
amplitude on that mode is D = κ(1−exp(−iθ)). The uniform excess
blocks the pair transition. In matched blank trials it excites
both positions of the pair with probability p. After the pulse
the uniform creation amplitude is zero. The reference pays 2mp
more than the loaded trial when the source returns to its initial
setting. Other modes cancel by matching. Equivalently, on the
two-component reduction, the excess starts with work m and ends
with diagonal work m(1−2p). The switch accounts for the difference.

B reads p by subtraction. On fresh copies measure the signs
of pair creation plus its adjoint, then of i times creation plus
its adjoint. Each also has the zero outcome for a blocked pair.
The work of disconnection is minus the real and imaginary parts
of D times these two signed readings, summed. The reader uses
the [parked source calibration](../electric_source/WORK.md) for κ.
It charges the full gain and phase uncertainty and four marginal
errors per sign difference. Divide the resulting work interval
by twice the positive blocked interval. This identifies the even
component. It cannot price a charge-odd term.

## Sampling assumptions

Counts are simulated independent draws. Each family uses a .01
simultaneous error budget with marginal allowance
√(log(2K/.01)/(2N)) for K rates and N trials per setting.

| Family | K | N | Seed |
| --- | ---: | ---: | ---: |
| Charged kinetic shifts | 128 | 8000000 | 1009 |
| Short guide | 128 | 8000000 | 1013 |
| Two-line charged interference | 432 | 8000000 | 991 |
| Moving occupations | 312 | 8000000 | 971 |
| Local arrivals | 256 | 2000000 | 977 |
| Pulse work | 144 | 8000000 | 983 |
| Selected exchange coincidences | 8 | 4000000 | 997 and 998 |

The charged interference and motion readers allow an additional
10⁻⁷ numerical error. Local counting and pulse rates allow 10⁻¹⁰.
The exchange subtraction allows 10⁻⁹ after combining four rates.
The tabulated 99% bounds apply per family, conditional on the
calibrations. The short-guide prediction and test also use the
charged kinetic family and dial, giving at least 97% jointly.
The pulse, dial, source and colour families give at least 96%.

The phase readers assume the initial branch in (−π/2,π/2) for
the kinetic difference or m and (0,π/2) for moving E. The
charged waits reach 8⁷ counts. The moving triples reach 4¹²+1.
These bounds require stable clocks and coherent bookings over
the full waits. They do not measure physical apparatus drift.
