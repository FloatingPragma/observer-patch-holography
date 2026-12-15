# What pays for the junction tests?

[Experiment](README.md) · [Sign proof](PROOF.md) ·
[Register](reserve.py) · [Release](release.py) ·
[Stationary prices](spectrum.py) · [Checks](test_interchange.py)

Use the [continuous charged generator](../joint_price/SPECTRUM.md),
the same work reference and the same electric unit
χ = 1/108. A signed transfer changes the electric reading
by j = 3 in magnitude. All prices are angular frequencies
per matched count, with vacuum price zero. The carrier,
local memories and flags have no additional intrinsic
price. Fresh records, resetting them, supplying matched
clocks and implementing the spectral switches are external.

## Can a finite work register preserve the comparison?

Take a register with nonnegative continuous energy. On a
fixed total energy E the incoming and outgoing settings
allow exactly the system lines at or below E. For an
ideal operation U retain A = Pout U Pin on these lines.
Use this [unitary on the two flags](reserve.py),

    [ A                √(I−AA†) ]
    [ √(I−A†A)         −A†      ].

The singular value decomposition reduces this to real
two-by-two rotations or reflections and unused unit
blocks. Each line of energy e has register energy E−e.
Apply the next operation only in the continuing branch.
Keep the first refusal as a separate outcome. The
setting and unused input flags must be available. The
reverse undoes an unobserved operation. This supplies
a collective implementation on each total energy.
Locality of these projections has not been established.

For a prescribed path with n operations, let every ideal
intermediate state have probability at most ε above the
available energy. In a common total-energy fibre the
success vector differs from the ideal vector by at most
n√ε. Insert projections one at a time and use contraction
of the other steps. Thus every terminal probability,
including a refusal, changes by at most 2n√ε. Here the
initial system is on an isolated line and the complete
ideal path preserves that line. Its register therefore
returns to its original credit. Common total-energy
phases do not distinguish the paths, which have matched
durations. Use the same estimate throughout a narrow
incoming credit interval. A separate read of the work
register during a path could destroy its coherence.

## A tail bound from the actual paid preparation

For the unmarked contact with one charge mobile, use
the midpoint oscillator convention. The two displacements
are ±α/2 for the full single-link write α. From the
[frequency certificate](../pair_source/PULSE.md),
1/20 ≤ θ < 5/4 and θ/sin θ ≤ 3/2. Hence

    ‖α‖² ≤ χj²/sin(1/20) < 2,
    Σ θ |α|² ≤ 1/8.

In the transported coordinates, each word component of
the positive ground ray is a norm limit of positive
sums of normalized real coherent vectors with coordinates
in the box |zₘ| ≤ |αₘ|/2. To see this, start with the
two equal positive vacuum components. Evolve in
imaginary time and normalize. Evolution for time s
in one word contracts z towards that word's vacuum
by exp(−sθ) in each mode and multiplies the normalized
vector by a positive scalar, as follows by expanding
in displaced number states. Exchange in imaginary time
has nonnegative entries in the word basis. Alternating
these factors converges to the full imaginary-time
evolution by the product formula for a lower-bounded
self-adjoint operator and a bounded perturbation.
The ground projection follows from the [isolated
line](../joint_price/SPECTRUM.md) and its nonzero vacuum
overlap. The argument works in each transported label
and memory frame.

For any finite approximant the sum of coefficients in
a word is bounded by exp(‖α‖²/8) times that word's
vacuum overlap. This follows by testing the expansion
on the midpoint vacuum. Thus the sum over words of
the squared coefficient sums is at most exp(1/2).
During the ordered comparison the controller retains
the coherent initial endpoint until recovery. The bound
can be applied to each initial endpoint separately,
including orthogonal control arms, and summed with their
weights. Recovery erases the record only at the restored
endpoints. A reference entangled with the label is
unaffected by this argument.

For each coherent component the initial oscillator
price is at most 1/8 in its own word. The static price
is below .13. A path whose net signed link counts have
squared norm k adds a displacement of price at most k/8
including the change of longitudinal field. Use the
triangle inequality on the combined longitudinal and
energy-weighted oscillator amplitudes. The price of
every displaced component is at most

    M = (√(.13+1/8) + √(k/8))².

During this comparison the settings between commands
have exchange disabled. A coherent vector has independent
Poisson occupations of means |zₘ|² in its present vacuum.
Its exponential moment at argument 2, including the
static energy, is at most exp(9.6 M), since
(exp(2θ)−1)/θ < 9.6. The triangle inequality on the
high-energy projections of the preceding positive sums
and the norm limit give

    ε ≤ exp(1/2 + 9.6 M − 2W)

for incoming credit W. This estimate uses no oscillator
occupation cutoff. The [route calculation](receiver.py)
finds k ≤ 29 on the angular words and k ≤ 4 on the
exchange. With W = 64 and 672 commands, including
the two setting changes, two source steps and two
conditional steps, the event allowance is below
4 × 10⁻¹³. This is a sufficient reserve. The cost of
the controller remains open. No claim is made about a
continuous implementation within each command.

## What changes during free release?

Prepare the two like charges at H,B and the opposite
partners at the far root and D. The [minimum field](../pair_source/FIELD.md)
is checked at all six placements by integer primal and
dual witnesses. The oscillator displacement from HB to
a placement is the signed sum of the three outward
writes times the changes of leaf occupancy. Their sum
is a pure gradient, so only two force directions are
needed as initial seeds. All three are kept in the
operator. The closing edge carries the [exchange
sign](PROOF.md). The full energy is

    H = H₀ + K,
    H₀(x) = Vₓ + Σ θₘ (bₘ+sₘₓ)†(bₘ+sₘₓ),
    K = g(2I−A).

Here A is the signed adjacency of the six-cycle
and 0 ≤ K ≤ 4g. Active contacts that join equal
occupancies contribute zero. During two counts all
three contacts and the field evolve together. The
[polynomial residual](../carrier_test/flight.py)
bounds the error in the whole vector by e. For the
opposite projection of approximate norm r this gives
the squared interval from max(0,r−e) to min(1,r+e).
The projection includes every field state and every
initial history. Four force blocks and total occupation
four retain 2970 amplitudes per sign. The residual
includes every omitted direction and occupation.

The mean activation work is 2g because the launch has
a sharp placement. Switching off returns ⟨K⟩ at stop.
For the ideal switches the net change is 2g times the
real overlap with the signed one-step cyclic shift.
The calculated mean uses the full norm error. It
does not assign a common price to individual releases.

Use a separate positive reserve W = 4096 for this trial.
In the intermediate fibre the register would cancel
the desired elapsed phase if both terms evolved freely.
Apply the additional phase exp(+itx) to credit x before
recombining, or equivalently suspend register evolution.
This supplied control commutes with the register energy.
For a line of energy h the resulting phase relative
to the common convention is exp(−ith). Omitting the
control is a [tested failure](test_interchange.py).

For the held vacuum ψ the squared norm of Hψ is
(V₀+2g)²+2g², below 2.3². In Hψ the two neighbouring
words have amplitudes of magnitude g in the same
oscillator vector. In either neighbour the expectation
of H₀ there is below .4 and its variance is at most
(5/4)/8 from one write. Hence

    ‖H²ψ‖ ≤ (.25+2g) 2.3 + 2g (4g + √(.4²+5/32)) < 11.

The first switch loses at most 11/W² in norm. At stop
‖H₀ exp(−itH)ψ‖ ≤ 2.3+4g < 6. The final placement
test commutes with H₀. Its lost probability from the
output cutoff on the ideal evolution is at most 36/W².
Together the two switches change any reported placement
probability by at most 58/W². A refusal is a separate
no-hit outcome. The field-on intervals include this
allowance. The ideal work means have no finite-reserve
tail correction.

## Can the lowest activation prices be resolved?

For this separate switch recenter the six displacements
by their mean. Set d = .024. Completing each oscillator
square gives the operator inequality

    H ≥ B + d N,
    B = K + diagₓ(Vₓ − Σₘ d θₘ |sₘₓ|²/(θₘ−d)),

where N is total occupation. The [scalar identity](Interchange.lean)
applies in quadratic form using the annihilation
operator on a vector. The second energy in each
reduced sign problem is therefore at least
L = min(λ₂(B), λ₁(B)+d). Other labels and passive
memory copies repeat the same calculation. The high
threshold uses an aligned input confined to that sign.
An uncontrolled opposite component could open the
low line first.

Use eight trial directions from the two forces and
their divisions by θ, θ+.04 and θ+1. Retain up to
four quanta. For trial price E < L and full residual
norm r the [spectral bound](../joint_price/SPECTRUM.md)
gives E−r²/(L−E) ≤ E₀ ≤ E and angle sine at most
r/(L−E). Project the actual held HB vacuum onto the
trial, including the displaced vacuum factor from all
modes. Subtract √2 times the angle bound from the
absolute overlap before squaring its positive part.
This bounds the success probability of the [positive
work switch](../joint_price/SUPPLY.md) at the first
responding step. The replay uses the original step
1/108 and bins of one step divided by 2²⁶.

All numerical spectral and propagation bounds use
floating point residuals. The estimates cover omitted
sectors and the stated register resolutions. They
are not interval certificates for arithmetic roundoff.
