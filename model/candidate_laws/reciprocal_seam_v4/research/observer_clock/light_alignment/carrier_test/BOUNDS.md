# What can the same recorded signs exclude?

The [experiment](README.md) compares trusted local analyzers.
The reference is isolated after preparation. In each trial
select a uniformly random Pauli axis independently of the
other choices. Use its transpose on the reference and the
corresponding axis in the calibrated receiver frame.
Retain misses as zeros. If h denotes a reported hit and
s the sign product, the mean of (h+3s)/4 measures weight
on the Bell ray Φ = (00+11)/√2. This follows by expanding
its projector as (I + X⊗X − Y⊗Y + Z⊗Z)/4. A no-answer
flag is orthogonal to the two-state output. There is no
division by an arrival rate.

[Recorded signs](records.py) · [Controls](controls.py) ·
[Tests](test_carrier.py) · [Scalar bounds](Carrier.lean)

## Two answers from one encoding

Write m for the probability of the initial root mark,
including every activated contact. Suppose the two
terminal answers, one for each choice, are marginals
of one joint encoding with the same untouched reference.
This includes local decoders on separate stored memories
with arbitrary prior entanglement. Extend the decoders
by keeping all flags and purifying their local operations.
Apply the two decoders to the joint encoding. The two
Bell projectors A and B pair the reference with different
qubits. Their product has norm 1/2. Indeed the contraction
between Φ on one pair with a free qubit and Φ on the other
pair with a free qubit is I/2. Additional erasure sectors
can only reduce the norm.

For any two projections with product norm at most c,
their weights x,y on a vector of squared norm m satisfy

    (x+y)² ≤ m (x+y+2c√(xy)) ≤ m(1+c)(x+y).

Apply Cauchy to the original vector and the sum of its
two projections. This proves x+y ≤ m(1+c), also for a
mixture by purification. The terminal statistic H is
the sum of the two Bell weights less 1.5m. Hence H ≤ 0.
The normalized sum of the two Bell vectors with free
qubit zero has weight .75 in each, attaining equality.
The [checks](test_carrier.py) also diagonalize their sum.

A phase-dependent communication channel can defeat this
comparison. For a concrete example use one neutral single
4 in a superposition across the two vacant guide rails
1192–1236 and 1239–1238. The rail index stores the qubit.
Supply coherent preparation and readout across the rails,
a common appointment and access to the same phase bit.
On each active rail the [v4 contact](../../../../dynamics.py)
has zero electric price. Its two visits transfer the
single with certainty. Applying the same phase to each
occupied rail root between visits returns it with certainty
on the π choice. The empty rail costs zero. Charge-gating
the requested output gives exactly the terminal sign law
of the carried label, with the same analyzer rotations.
The extra neutral launch has energy g and the phase
intervention has zero mean work there. A route chosen
independently of the phase would give a different test.

## Ask at the intermediate stop

Let F be total Bell weight beside the charge at count one.
Measure the contrast D as the tip probability for zero
phase less the tip probability for π on continuing trials.
All three probabilities include the root misses. The only
effect of the setting on the charge comparison must be the
stated occupancy phase. Other settings, any transfer of
the setting bit to a **charge** reader and a disturbance
of the reference require separate controls.

At count one let Q be the direct sum of the two local
Bell projections in the root and tip sectors. Bring the
final tip effect E back through the fixed second leg.
For Z equal to the occupancy sign, D is the expectation
of O = E−ZEZ. This is the off-diagonal part of 2E−I,
a Hermitian contraction with block W from tip to root.
In particular the early test makes no independence
assumption about the charge path and memories at count
one. Compare the two statistics on the same preparation
by choosing stop or continue independently.

Put b = ‖A W B‖, where A and B act in the respective
sectors. If W acts only on the charge, field and
auxiliaries disjoint from the decoded memories and
reference, b ≤ 1/2 by the Bell contraction. This allows
a separate messenger moving on the second leg. Its
dynamics drops out of the charge effect. On the two
neutral rails the single is split equally at count one.
If a missing messenger is reported as an erasure, its
early Bell weight for the independent launch is m/2.

For general W, ‖Q O Q‖ = b. Dilate O to the reflection
with diagonal blocks O, −O and both off-diagonal blocks
√(I−O²). Its positive projection P has weight (m+D)/2
on the input embedded in the first copy. Extend Q by zero
on the other copy. Then

    ‖P Q‖² = ‖Q P Q‖ ≤ (1+b)/2.

Use the sum inequality with weights F and (m+D)/2.
This gives the observable bound

    2F − m + D ≤ √(2+2b) m.

The cut statistic C subtracts √3 m from the left side.
Thus C ≤ 0 for untouched registers. Taking W = I gives
largest eigenvalue √3 for 2Q−I+O, so this constant is
sharp. An observed positive excess lower bound L and
upper mark bound M imply b ≥ (√3+L/M)²/2−1.

## What survives both tests?

Prepare two local memories with the unused one in 0.
On charge transfer exchange their contents and rotate
the receiving qubit by R. Reverse with the adjoint.
The [embedding](controls.py) sends a label a at the
root to (a,0), and a at the tip to (0,a). It intertwines
the full exchange and each occupied analyzer. It commutes
through all position and field operations in the experiment.
Consequently the two implementations have identical
records even with unequal, noncommuting field generators
at the endpoints. Extending the preparation and supplier
through this isometry also preserves every work result.
The extra unused memory is a construction choice. This
equivalence concerns the specified operations on this
subspace. An independent probe of the unused memory
would enlarge the experiment.

## Calibration and finite counts

The root and reference share a calibrated chart. At the tip
infer the proper rotation U between the analyzer axes from
nine pilot sign means, 2¹⁴ independent activated contacts per
entry on the zero-phase path. In the two-component model
their expectation is pU for terminal tip rate p. Freeze
the nearest proper rotation V in Frobenius norm. Each
pilot error is bounded by

    ε = √(2 log(2 × 18/.002)/2¹⁴)

except on a joint event of probability at most .002 for
both contacts by Hoeffding. The fitted matrix satisfies
p‖U−V‖ ≤ 6ε by comparison to U and the triangle inequality.
The mean matched product is tr(VᵀU)/3 on a hit. The
fraction of Bell weight lost is ‖U−V‖²/8. This pilot
calibrates signal axes only. The exclusions hold for
any frozen proper rotation.

At each contact use N = 2¹⁶ independent activations in
each of the terminal and stop tests. For the two fair
terminal choices record trials, marks, requested hits,
product sum and tip reports. For the stop record trials,
marks, tip hits and product sum, root hits and product
sum. A randomized terminal trial scores

    H sample = (h+3s)/2 − 1.5 mark,
    D sample = 2 (phase sign) (tip report).

The sign is positive for zero phase. At the stop score
(h+3s)/2 − (1+√3) mark. Add its mean to the D mean for
C. With r = √(log(2 × 6/.008)/(2N)), the simultaneous
allowances are 3r for H, √((2+√3)²+16) r for C and r
for the stop mark rate. These use the respective score
ranges and independent samples for the two parts of C.
The six bounds need no independence between statistics.
Together with the pilot the coverage is at least 99%.

| Root | H | C | Lower b |
| --- | ---: | ---: | ---: |
| 1207 | .24287 | .12633 | .802 |
| 1197 | .24255 | .12711 | .806 |

The [replay](reading.py) draws synthetic counts at the
central numeric probabilities using each root address as
seed. It draws the unknown link before the pilot. The
separate prediction uses the worst pilot error, the full
[flight allowances](FLIGHT.md) and the score widths.
It places H above .20 and C above .073 at both contacts
on the coverage event. Even subtracting the measurement
allowances .02241 and .04087 from those floors leaves
both exclusions. These are operating characteristics
of the specified construction and artificial samples.
No laboratory measurement is asserted.
