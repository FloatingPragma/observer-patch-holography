# Can a work register and two clocks agree?

**The same freely evolving store used for the inverse
cancels the phase signal.** Two independently prepared
stores with matched phases give the signal back. A
narrow credit window gives a debit even if phase coherence
is unavailable.

[Experiment](README.md) · [Supplier design](SUPPLY_PLAN.md) ·
[Switch](supplier.py) · [Clock records](reading.py) ·
[Energy bounds](SPECTRUM.md) · [Tests](test_joint_price.py)

## What is supplied?

Use the lower and dual sector, with a reversible source
transition for this selected word and its connector. This
is a dedicated source. The success rates here refer to
an attempted transition on that sector. They exclude the
cost of selecting the word from a different pump. The
sharp write from blank costs .25 for the unweighted
electric square. Under the principal continuous action
its mean costs .2655291043, comprising .1197024981 in the
static field and .1458266062 in the transverse displacement.
A wait preserves its energy. Loading a stationary pair
requires a different operation.

Assume a calibrated register with nonnegative continuous
energy and a reversible switch between input and output
settings. The price includes the register and the
Hamiltonian selected by the setting flag. The flag and
readout memory have zero intrinsic price here. As in the
[equal-price test](../../../../openwave/row_23/price_swap.md),
a coherent controlled change of apparatus generally
requires a phase resource. Controller timing, supplying
fresh registers and resetting observed records remain
external. The construction below specifies what would
pay the charge and field bill within that boundary.

## One switch on each total energy

Let the input be a sharp line of price e and give the
register credit x. Let cⱼ denote the target launch
amplitudes in output energy lines, with increments
δⱼ = Eⱼ−e. Only keep indices with δⱼ ≤ x. On those
lines the register ends at x−δⱼ. Call the retained
column v and let s = √(1−v†v). In the input plus retained
output space use

    [ s     −v†              ]
    [ v      I−vv†/(1+s)     ].

Each column has total price e+x. The [scalar identities](Price.lean)
give orthonormal columns including the cases v = 0 and
s = 0. Take the identity on unused channels. Finite
energy permits only finitely many output lines here.
The direct integral over x is unitary. Equal-price
lines share a register displacement. A refusal retains
the input credit. The inverse undoes an unmeasured
attempt including refusals. Measuring a success can
prevent that reversal.

The rule uses the full joint energy to decide which
transitions a register can fund. It is an added collective
apparatus. This experiment provides no local implementation
of its spectral comparison on the original v4 carriers.
No special battery spacing is set to the predicted charge
price.

## Reading a debit

From the blank use the sharp connector and, for enabled
contacts, the equal-amplitude split including all tip
writes. For activation from the held pair the same local
splits start with its vacuum. The oscillator amplitudes
in the midpoint chart are respectively the connector
displacement minus s₀ and just −s₀, with s₀ the shift at
the roots in [the energy calculation](SPECTRUM.md).
The centred comparison additionally displaces the
transverse field so the midpoint amplitude is zero.
It is a different preparation.

For measured electric unit χ set b = χ/2²⁶. Begin the
register in [kχ,kχ+b), incrementing integer k from zero.
Measure its remaining credit to bin width b. If the
observed bin is j, the debit lies within b of kχ−jb.
The [calculation](supplier.py) bounds all possible bins.
It checks that every lower credit misses, the first
responding interval lies above the entire predicted
ground price and its top is below the second price
floor. Therefore every success in that window leaves
the same ground ray irrespective of the incoming
register phase. A hit loads the measured energy into
the selected sector. The loading rule needs a sharp
source, the specified calibration and sufficient energy
resolution. The bin width is a precision choice after
the frequency comparison.

To bound the rate, let q be the magnitude of the trial
vector's overlap with the requested launch, and η its
norm allowance outside the true line. The success
probability is at least

    max(0, q √(1−η²) − η √(1−q²))².

This follows by splitting the launch and the ground
ray along the trial and its orthogonal complement.
For a coherent input project its amplitude onto the
retained modes while keeping the Gaussian normalization
of the full input. Repeated creation divided by the
occupation number gives all retained components of its
exponential series. No independent normalization of
the truncated vector is allowed.

The first held response occurs at step 13 with success
above .79. Each direct single response occurs at 14 and
both together at 15. All direct success rates exceed
.70, also at half exchange. From the held pair the
single steps are 1 and the joint step 2 with success
above .97. Sixteen fresh attempts at each step miss
a responding setting with probability below .30¹⁶.
These statements describe calculated support and
probability bounds under a supplied ideal detector.

## Two independent path memories

Use the [local control approach](../../../../openwave/row_23/alternating_price.md)
with independent balanced bits A and B enabling the two
contacts. Here the controls operate throughout a common
dwell. A local split is a balanced two-word rotation with
the full electric write, producing a positive superposition.
A blank control retains the held pair. Reverse the launch
and compare both memories, retaining failed charge returns.
With ideal drives let z₁₀,z₀₁,z₁₁ be the coherences with
00 multiplied by four, oriented so a positive increment
δ gives exp(−i nδ). The three comparisons are

    z₁₀ = XI + XZ + i(YI + YZ),
    z₀₁ = IX + ZX + i(IY + ZY),
    z₁₁ = XX − YY + i(YX + XY).

Each product denotes a sign mean. In each quadrature a
fair choice between the two displayed terms gives a
binary mean equal to half the component. Include the
minus sign on YY. The blank amplitude cancels alternative
histories which fail to return in the overlap. There is
no division by a return probability. Multiplying either
local control by an independent phase leaves
z₁₁/(z₁₀ z₀₁) unchanged. A joint phase error can spoil
that comparison. The individual prices require calibrated
local phases.

## Where the phase reference enters

With ideal drives the signal is a sum of exp(−i nδⱼ)
with weights |cⱼ|². With a single conserving register,
let both store and system evolve during the dwell before
applying the exact inverse on the same register. Each
whole energy sector only gains exp(−i n(e+x)), also
on the blank. The signal is then one at every count.

For the supplied comparison use a uniform coherent
register on [W,2W] with W = 16g at the original rate.
Leave it to evolve and use a **fresh** independent copy
with the same launch phase at the second switch. Record
acceptance of the first switch without disclosing which
funded energy was chosen. A refusal has zero overlap
with the always-funded blank. For increment δ ≥ 0 the
first register's overlap with the blank is
max(1−δ/W,0), by the overlap of the two support intervals.
During the dwell the common free evolution of the spent
register cancels in that overlap. The inverse with a
fresh register supplies the same factor. The relative
system phase survives. The resulting weight is

    |cⱼ|² max(1−δⱼ/W,0)².

The total of these weights is at most one. A supplier
diagonal in energy instead leaves distinguishable credits
at different increments. The [tests](test_joint_price.py)
enumerate both registers on a discrete example with
degeneracy and check the same-register cancellation in
each energy sector.

## How precisely could the clocks agree?

The lowest weight exceeds .97 on all tested paths.
Allow all other phases arbitrarily. At n = 1, 2, 4, …
through 2²⁷ local comparisons, take 2²⁰ independent
signs for each of the six quadratures. For one apparatus
and rate, a union of 168 Hoeffding bounds at radius

    ε = √(2 log(2 × 168/.01) / 2²⁰)

gives at least 99% simultaneous coverage. The complex
error is at most 2√2 ε. For a lower weight p the angular
uncertainty is at most asin((1−p+2√2 ε)/p) by the
tangent to this disk. Start with an increment within
half a radian of zero. Double the previously recovered
angle before choosing the nearest lift of the next one.
Reject the comparison if twice the preceding angular
allowance plus the new one reaches π. Absolute phase
calibration, the short initial branch and control of
drift across the whole dwell remain premises.

The replay encloses synthetic counts. It places the
unmeasured lines in the disk above and widens the
ground contribution by the spectral interval at each
stop. The two endpoints of each plus probability are
translated into count bounds using the same uniform
quantile for that setting, seed 11971207. Binomial
quantiles are monotone in the probability. This permits
all intermediate count outcomes for that draw. The
decoder takes only the count rectangles, the common
weight floor and the initial branch. It includes the
half diagonal of each rectangle in its angular error.
These are sensitivity tests of a predicted count law.
They are not independent laboratory data or direct
Collider trajectories of length 2²⁷.
