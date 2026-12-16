# Can the same charge distinguish an oriented loop?

[Observers and the selected chart](README.md) · [Reserved settings](https://github.com/FloatingPragma/observer-patch-holography/blob/366abf7c28b7cf3f54035f227c5735e8d8ae9a7e/model/candidate_laws/reciprocal_seam_v4/research/observer_clock/light_alignment/paired_motion/polarization/rotated_chart/FIELD.md)

## Choice of measurement

An exploratory calculation at two, four and eight counts suggested
a cubic odd return amplitude on the resting pair of tags but a
linear signal at the centre. It used both signs of phase strengths
1/8 through 1/64 in successive halves. Those settings are exploratory.

Keep the filled bank and its extra resting charge. Supply oriented
phases on the actual steps in the selected instrument. Each step
from j to i gets phase β times the X component of rᵢ × rⱼ divided
by two, measured around the selected centre. Leave the prices fixed.
Compare both X polarizations at the centre and on the returning
constant mode. Check whether a field restricted to A to B transfers
can split the resting frequencies to first order.

Reserve 11 counts and |β| = 3/64 for the count prediction. For each
home predict negative-phase occupation from positive-phase occupation
with the two X labels interchanged. A Y half turn should reverse both
signs while preserving the seats. This is a symmetry test. The centre
comparison must also distinguish the signs at a pilot setting.
Use a scalar transport control and check a change of phase convention
on the entire preparation and the two readers.

## Finite implication

Freeze both reconstructions in the [chart experiment](README.md) at
the same 299 locations. Use the same reconstructed steps,
reflections and filled preparation. This new phase controller
acts on the decoded moves. It supplies no calibrated magnetic
field. The sum of the oriented triangle phases around a path
returning to its launch is β times its signed projected area
with the stated order of the endpoints.

Write S for the two constant B columns and m for the positive
price from the [balanced fork](../fixed_fork/TREE.md). With
fixed prices and arbitrary differentiable transfer Q(β),

    h(β) = [ −mI     Q(β)† ]
           [ Q(β)     mI   ].

At zero phase Q(0)† S_B = 0, where S_B is the B part of S.
Consequently h(0)S = mS. Differentiate the finite propagator
between the same two columns. At zero each integrand between
them reduces to the phase exp(−itm) times S†h′(0)S. This
vanishes because the perturbation connects opposite rails.
Even the complex return has zero slope at every fixed stop.

The two lowest positive frequencies have the same protection.
Squaring h gives diagonal blocks m²I + Q†Q and m²I + QQ†.
Each singular value s contributes the pair ±√(m²+s²).
The trial plane S_B has ‖Q(β)† S_B‖ = O(|β|). By the
variational principle the two smallest squared singular
values lie between zero and O(β²). Both frequencies therefore
stay between m and m + O(β²) for fixed m > 0. This rules
out a linear resting split on this finite bank for every
such transfer change. A different price response or an
increasing sequence of banks requires a separate argument.

## What survives at the central seat?

Use the two pure X inputs (1,±1)/√2 as supplied preparations
of the same resting addition on the filled zero-phase bank.
Stop after t matched counts. On separate copies ask whether
a uniformly chosen tag seat is occupied, either on the B
constant mode or on B at report 5854 on copy zero. Include
the filled inventory in every trial. For reader columns R,
filled projection P and added column v, the hit probability is

    ‖P U†R‖²_F / 2 + ‖v† U†R‖²_F / 2,    U = exp(−ith(β)).

This follows by summing the occupied columns, then averaging
the two seat questions. The first term cancels between inputs
even when the pulse moves the filled charges. At the centre
the left and right columns differ. The resting cancellation
need no longer hold. [Propagation of the derivative](field.py)
uses a lower triangular generator with h(0) on both diagonal
blocks and h′(0) below. At eight counts the two added terms
at the centre have slopes ∓.000381234. Both return slopes
vanish. A finite phase can still give different returns.

The Y half turn preserves each reader plane and the original
filled bank, exchanges the X inputs and negates every signed
area. Conjugating the whole release thus predicts the negative
setting by interchanging the positive settings' two readings.
This tests the symmetry and the detector together.

| Hits with X+ input less hits with X− input per million at positive β | Observer 0 | Home 1597151106 |
| --- | ---: | ---: |
| Centre at 8, β = 1/16 | −48.18 | −47.19 |
| Return at 8, β = 1/16 | +30.02 | +29.47 |
| Centre at 11, β = 3/64 | −34.50 | −34.70 |
| Return at 11, β = 3/64 | +20.40 | +21.92 |

Use stream 14 with the same seed and home convention as the
[replay](README.md#replay). The simulated 2³⁸ trials per
frequency give a Hoeffding radius below 4.245 per million
at .0001 risk. Allow 8.49 per million for each difference
and at most .0032 joint risk across all 32 frequencies.
At 11 counts the largest discrepancy from the prediction
is 2.75 per million including both readers and homes.

[Independent tests](test_field.py) propagate just the added
charge forward and take a centred difference at step 1/4096.
The slopes agree within 10⁻⁸. Scalar transport loses the
polarization contrast. A dense occupied calculation on the
17 central reports checks both rates and a change of phase
convention including preparation and readers. These checks
bound sampling error separately from numerical comparisons.
There is no interval certificate for floating point error.

Both observers use reconstructions of the same archive with
fresh simulated preparations. This measures a response of
the chosen detector to controlled loop phases. Inferring a
magnetic moment would need a calibrated source, its work
and an identification of the measured energy shift.
