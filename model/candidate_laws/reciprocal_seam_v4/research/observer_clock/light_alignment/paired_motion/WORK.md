# What does one paid detector weigh?

**On independent copies the two homes read a lowest
line near .16417 radians per matched count.** The line
depends on the holding rule. Its frequency is a property
of the charged apparatus.

[Construction](README.md) · [Electric reader](electric.py) ·
[Motion](charge.py) · [Transfer flags](reader.py) ·
[Checks](test_paired.py) · [Scalar identities](PairedMotion.lean)

## What is charged?

Begin with an empty register. Supply two copies of the
[contact survey](README.md) joined electrically only at
the chosen home. In one copy create a negative lower and
a neutral upper at the two terminals of one booking. In
the other create their charge conjugates. The second
register, the positive dual, the neutral markers and
their zero intrinsic prices are construction choices.
The two charges can move separately. Every sign reversal
preserves the assigned square cost.

Use the minimum continuous electric field on this
component with unit conductance. Keep the exterior
disconnected. On a hop the ordinary signed exchange
supplies the change of divergence. A supplied reversible
adjustment takes the resulting field to the minimum at
the next location. It removes the remaining divergence-free
part, with its work charged to the apparatus. On a
coherent superposition the operation is controlled by
the bookings. It leaves no path log. This is a restriction
to a moving basis of minima with unit transport amplitude.
The Level 4 [active oscillators](../field_record/GAP.md)
are absent. There is no derivation of this adjustment
from a native v4 repair.

In a single register let uᵢ be the unit electric flow
from terminal i to the home. At their junction each copy
carries the opposite current to the other, so neither
needs a third charge there. The flows occupy disjoint
edges. Their square costs add exactly. For charge
magnitude three in thirds write

    Gᵢⱼ = (9/108) ⟨uᵢ,uⱼ⟩.

G is one twelfth of the terminal block of the inverse
grounded graph Laplacian. This follows by summing
voltage drops against the unit source. Equivalently
measure the two single returns and the whole transfer
between i and j, then use polarization. The charge
sign on a transfer is checked at both ends. The direct
holding price is Gᵢᵢ.

## How does a change of ground enter?

Use the [return adjustment](../return_field/BOUNDS.md)
on the 1177 terminals. In the first setting each gets
one vote. In the second each occurrence in a booking
gets one vote. Normalize to weights p. At i add the
controller price B − 2(Gp)ᵢ + pᵀGp. Use B equal to one
plus the largest required compensation at either setting
of this home. The price above B becomes

    Wᵢ = Gᵢᵢ − 2(Gp)ᵢ + pᵀGp = ‖uᵢ − Σⱼ pⱼuⱼ‖²/12.

Ground changes add a common flow to all uᵢ. Thus W is
independent of ground. B is paid once per register and
subtracted once in reporting. Direct trials omit the
controller. No observed mobile price enters these laws.

The replay grounds each home separately. Round proposed
voltages at 2⁻⁴⁵ and check the integer current residual
r. For a unit input the maximum voltage occurs at the
source and is at most the length of a path home by the
trial flow along it. The inverse entries are nonnegative
by the minimum principle. Hence each G entry has error
at most D‖r‖₁/12 for maximum shortest path D. The two
depths are 144 and 145. The worst error is below
3.73 × 10⁻⁹. Allow four times this for W and 10⁻¹²
for its evaluation. The numerical estimates from the
two homes agree within 4 × 10⁻¹⁵. The integer residual
bounds concern the field calculation. The remaining
matrix calculations use floating point.

## Which release is paid for?

Let T be the [paired difference operator](README.md).
The two assignments put the lower at terminal a or b,
with price Wₐ or Wᵦ. For the shared rule use their
mean U. This is a generator choice. It can be represented
by compressing the two holds to the equal coherent sum
of their labels and respective field minima, with a
booking hop preserving the assignment. Equivalently
sum two half-duration diagonal holds while transport is
off to obtain the diagonal phase. Combining that price
and continuous hopping as H = T + diag(U) is a further
assumption. Sequential finite pulses need not give
exp(−iH). No interaction binding the two marks has been
derived. Read the marks and the location of the lower on
separate copies. The shared column can be decoded onto
one assignment and encoded again coherently.

Use the positive lowest column v. Its energy E is the
direct bill vᵀHv, with ‖Hv−Ev‖ below 10⁻¹⁰. To check a
lower bound solve (H−s)z = 1 at s = E−10⁻⁷. Check every
entry of z positive and every entry of (H−s)z above .99.
For any real input with entries zᵢ aᵢ its excess over s is

    Σᵢ aᵢ² zᵢ [(H−s)z]ᵢ + Σᵢⱼ wᵢⱼ zᵢzⱼ (aᵢ−aⱼ)²,

with the second sum over unordered links. This is
`floor` in the [scalar checks](PairedMotion.lean). Apply
it to real and imaginary parts. Positivity on the connected
graph gives a simple lowest line. The interval for the
shared terminal return, including the field allowance,
is [.16417061,.16417075]. Its mean holding and hopping
parts on v are .15496269 and .00920804. The direct home
prices differ by about .01002 even for the shared rule.

## Does the source detect a constant?

Use the [positive work switch](../interchange/WORK.md)
with the normalized product of the two proposed columns
as the output from blank. This collective preparation
uses the computed field and kinetic law. No transfer
frequency is chosen from a laboratory mass. The switch
accounts for the sum of the two register prices.
For bounds L,U on the minimum and trial bill use credit
2U + 1/108 above both controller bases. This threshold
is selected from the bills. Keeping every refusal gives
success at least

    (credit−2U)/(credit−2L) > .99997.

Indeed every refused line costs more than the credit.
Adding 1/108 to each carrier forbids success. Adding
1/108 to one and subtracting it from the other preserves
the entire switch. Assigning the same price to both
signs uses conjugacy. The switch by itself cannot establish
that symmetry. The [small independent calculation](test_paired.py)
keeps the reverse operation and the unused flags.

Use fresh copies with credit eight above base for the
detector and motion. The maximum row weight is 3π/8,
so each kinetic norm is at most 3π/4. The maximum
static price is below .6. Both registers together cost
less than six. No filtering of the measured column
occurs in these trials.

## What do two and four counts record?

Use the [distributed work pulse](../energy_ports/README.md)
with rows √Uᵢ vᵢ and √wᵢⱼ (vⱼ−vᵢ). Thus J†J = H.
The drive exchanges the column and these records with
blocks J and J†. It conserves the assigned system plus
record price. A line E transfers with probability
sin²(t√E). Check using the full matrix exponential
action on each separately grounded preparation.
The pulse gain is supplied and can be compared on held
transfers with hopping disabled. Changes to the price
absent from the pulse would escape this detector.

On the first increasing lobe the two-count rate p gives
E = (arcsin(√p)/2)² and predicts 4p(1−p) at four.
The uniform trial puts the lowest price below .187,
inside this branch for the terminal return. The
function sin²(t√E) has derivative bounded
by t² on positive prices. Hence the numerical column
residual adds at most t² times that residual to the
single-line prediction. The table rounds the inferred
intervals outward. The rates and sampling use the
nominal calculated matrices.

| Home | Transfers at 2 | Inferred energy | Forecast rate at 4 | Transfers at 4 |
| --- | ---: | ---: | ---: | ---: |
| 1597151118 | 4402931 | .163881–.164395 | .997398–.997650 | 8367472 |
| 1597151106 | 4403477 | .163908–.164421 | .997385–.997638 | 8367694 |

Each entry uses 8388608 synthetic independent copies at
its stop. Two-sided Hoeffding intervals use risk .0025
each for the four frequencies. Both withheld frequencies
agree. The two inferred energies resolve the apparatus
price conditional on this single-line calibration.
They do not resolve a free particle or its spin.
