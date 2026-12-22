# Does the electric signal weigh the clock?

**The receivers can measure an electric contribution of an
individual cycle. It cancels out of the comparison that selects
the next move.** This result concerns Unison Duplex, on either
hand with the [specified coherent opening](CLOCK.md). The
final law remains open.

## 1 · Substrate

### Separating two contributions to the ledger

Write K for the current from moving whole units, r for the
power on a single return and D for the oriented home difference.
The [current calculation](CLOCK.md) gives J = K − D Δr.
Use Y and H from the [electric mesh](../unison_loom/connection.py).
The central reading of Y is one. Hold the ternary transfers and
K fixed. Compare two calculations starting at the same opening.

* The first has the entire wave current J.
* The second posts only K for the wave.

After each transaction the electric matrices in the first
calculation equal those in the second minus (D r) Y. Its link
from i to j differs by the factor

    exp(−H Y D Σr),

with the sum over local comparisons up to that transaction.

To prove this, start with zero return power. The link factors
commute with every block diagonal link and electric matrix.
On each closed ring they multiply to the identity, since the
home differences telescope. This also applies to the ring
based at each input of the gradient. Hence both calculations
have the same loop kick. Posting the two currents gives the
next electric difference by subtraction. Exponentiating for
the drift multiplies the previous link factor by precisely the
next one. This proves induction. The [matrix test](test_duplex.py)
also advances a separate mesh with the return current removed.

Every eligible move joins a full center to a vacancy. Both
have r zero before the transaction. Consequently the oriented
electric gain for the bid is the same in both calculations.
The center motion still sources the field. The pulse still
sets **when** a move is eligible. Link phases and local
electric readings can distinguish the calculations. The
cancellation concerns the loop kick and the gain on eligible
edges. It does not erase the emitted signal or establish that a
different physical preparation would have identical readings.

## 2a · Observer measurements and effective quantum fields

### What is the size of the radial contribution?

Count each edge once. Let F be the central electric reading
with the return gradient removed. In the units of the bid,
the difference of the two electric costs is

    ½ Σ (F − D r)² − ½ Σ F² = ½ Σ (D r)² − Σ F D r.

The first term uses only the integrated current readings.
For a single center in the open part of a cycle this is
3r²/2. With the Spindle hand it gives **3/32**, and with
the Loom hand **1/6**. Both vanish at full concentration.
Averaging over the readings of an isolated standing cycle
gives 1/16 and 1/12 respectively. The [reader](radial.py)
uses no power readings to reconstruct D r. After t measured
currents its allowance per edge for the first term is
t e (|D r measured| + t e/2) for e = 0.5001 × 10⁻⁶.

The other term depends on the surrounding field. Even the
first term does not add unchanged in a crowd. Neighbouring
open centers contribute a cross term −rᵢ rⱼ. There is no
corresponding extra attraction in the bid from this term.

### A closed cycle can exchange work

For an isolated center let a be the nonzero power of a spoke.
Opening posts −a on each of its three edges in the orientation
toward the center. Closing posts +a. Intermediate changes of
spoke power vanish. If B and C are the sums of the three
central gains before the opening and closing wave kicks,
respectively, the sum of those two changes in half the square is

    −a B + a C + 3 a².

The loop force has zero central divergence at the home. This
follows by cancellation of the two oppositely oriented terms
of each ring. Between those two gain readings the opening has
already contributed −3a. Thus C−B is the net intervening
ternary inflow less 3a. The cycle exchanges a times that
inflow in these units. The sign depends on the surroundings.

The [work test](electric.py) uses the recorded loads and
the gains and final voltages on the three edges. It tests
all 35 complete cycles of the single Spindle launches and
all 46 on Loom in the [ranged surveys](README.md). Three
and one respectively have positive work outside rounding
error. One and two respectively have negative work.
The others admit zero. All agree with the predicted work
within the sum of the half square rounding bounds.

### Does the ordinary closing meter see both currents?

Use one row per home per transaction. Let s be its change
in ternary stock from opening, taken from the last local
exchange. Form two columns X from the measurements.

1. The first is the cumulative inflow of whole units.
2. The second is the change in total power from opening
   less the first column. On these launches all powers
   are multiples of a twelfth, so the rounding intervals
   each identify a unique value.

Take differences from the lower numbered home to the higher
on each contact to form the two columns D of edge readings.
Let y be the original noisy closing voltage in the same
orientation. The electric divergence equals s plus the
two columns of X. A loop kick has zero divergence. Thus
summing by parts gives a test of the two predicted unit
coefficients. The [calculation](electric.py) uses

    A = inverse(Xᵀ X)
    estimate = A (Dᵀ y − Xᵀ s)
    covariance = A Dᵀ D Aᵀ / S.

Here S = 1/3 is the precision of the [closing meter](../unison_loom/law.py).
Its independent Gaussian errors do not enter any bid,
repair or stopping decision on these runs. The covariance
conditions on X and includes shared edges. A held release
has no first column to measure. A control on the test data
removes the rotation current from the closing voltages alone
and recovers one and zero on calibrated comparators.

| Hand and seed | Moves ± one standard error | Rotation ± one standard error |
| --- | ---: | ---: |
| Spindle 63192 | 1.000 ± 0.119 | 0.977 ± 0.230 |
| Spindle 81193 | 1.011 ± 0.038 | 1.086 ± 0.080 |
| Spindle 93193 | 1.015 ± 0.046 | 0.829 ± 0.094 |
| Loom 63192 | 1.099 ± 0.122 | 1.113 ± 0.199 |
| Loom 81193 | 0.946 ± 0.038 | 1.032 ± 0.066 |
| Loom 93193 | 1.016 ± 0.045 | 0.924 ± 0.078 |

These are separate ordinary releases. The apparatus and
noise streams at a shared booking overlap. The table gives
no pooled significance. In each row both coefficients are
over four standard errors above zero. The same test of the
rotation contribution on an isolated Spindle launch at
seed 93193 gives 0.17 ± 1.18, compatible with zero and one.
The subtraction checked by the [current reader](radial.py)
alone is an accounting identity. The closing meter tests
that identity with a separate measurement.

### Can all the savings become energy of this one signal?

Consider a run of consecutive moves between two complete
standing cycles in a single release. At both ends the
packet is fully concentrated, with the same power and
local shape up to transport and an overall phase. The
wave has no outstanding returns. Any intrinsic energy
that depends only on this profile and is independent of
position and common phase has the same value at both ends.

Now count the change in half the squared central voltage
across the wave kick alone, on the three edges leaving
each departure home. On this launch only the crossed edge
changes. Every move saves a positive amount before rounding.
The [calculation](electric.py) bounds the sum from below
using both sets of recorded voltages. All 21 such runs on
Spindle save more than 0.122 each, and all 26 on Loom save
more than 0.020 each. The two endpoint energies cannot
account for that amount. This excludes assigning all those
savings to the intrinsic energy just specified. Other field
terms, an interaction energy or a controller could take
part in a balance. No independent receipt for them follows
from the bid.

## 2b · Emergent consensus universe

The costs here refer to one declared central electric term.
No mechanical energy of the controller, relation to an inertial
impulse, physical action scale or gravitational coupling has
been established. In particular neither the radial square nor
the phase inherited from the hand measures a rest mass.

A further limitation follows from the path rule. A full
translation has the signal speed and never advances the
internal cycle. Waiting completes a cycle at a fixed home.
Changing a favourable bid to a still larger winning one
cannot change the size or duration of that move. This
experiment does not give a continuous response of momentum
to impulse. It leaves open a different law or a collective
response over many comparisons.
