# Which mass can the rim measure?

**2a · A single launcher can weigh a returning
tracer even when the [exit angles](RIM.md) have
zero contrast.** Draw the launch sine uniformly.
The ratio of two mean flight times fixes the rim
speed. A second work setting fixes the rim rest
energy. The whole interior can have an unknown
scalar contribution to the rest energy.

[Design](CLOCK_PLAN.md) · [Clock and volume reader](return_clock.py) ·
[Registered control](CURRENT.md) · [Checks](test_return_clock.py)

## What A measures

On a stationary spherical ball A sends a marked
signal inwards. At first exit an identified rim
receiver reverses it. A takes half the elapsed
time on A's clock after subtracting the calibrated
turnaround. Require reciprocal paths and a common
static rim calibration. Keep all launches and
reject the inference on missing, late or ambiguous
returns. No interior clock synchronization enters.

Use light and two releases of one tracer. The
source supplies a calibrated work increment h
between releases. Assume it reaches that tracer
after all field and apparatus work. Its initial
energy E and rim rest energy m are unknown. Use
light speed one. The work instrument fixes the
energy unit.

## 1 · Why the interior cancels

Use a regular static spherical geometry with
positive lapse N equal to one at the rim, area
radius r, rim radius R and proper radial element
dℓ. Let U increase inwards by |dℓ|/r and set
X = r/(RN). A tracer with local rest term m H(U)
has H positive and H(0) = 1. Assume the local
dispersion

    (E/N)² = p² + m²H².

Allow an arbitrary static scalar H. Require the
same geometry for light, angular momentum
conservation and no other work or delay.
Put u = √(1−m²/E²), z = NH, F = √(1−(1−u²)z²)/u
and W = XF. For light set u = F = 1. Assume each
W decreases from one to zero and gives simple
turns throughout the ball. Retain the first
return on each chord. A launch at inward sine
b has angular momentum REub. Its radial momentum
in magnitude is REu √(W²−b²)/r.

Divide |dℓ| by the local radial velocity and by
N to get the rim duration. The same derivation as
for the [weighted survey](../../../openwave/row_26/timelike_volume.md)
gives

    T(b) = (2R/u) ∫_{W≥b} X² dU / √(W²−b²).

Average with **uniform b**. The integral of
1/√(W²−b²) over b from zero to W is π/2 for
every positive W. Exchanging positive integrals
therefore gives

    mean T = (πR/u) ∫ X² dU,
    u = mean T(light) / mean T(tracer).

Taking a mean of ratios or using the usual
twice-sine density would lose this cancellation.
It works in a circular section as well. A timing
success alone cannot select three spatial dimensions.

For the first two slow settings write γᵢ =
1/√(1−uᵢ²). Then

    m = h/(γ₁−γ₀),     γ₂ = 2γ₁−γ₀.

Require a resolved positive denominator. Predict
the mean at the third setting before comparing
it with the clock. Leaving out the last increment
must fail. The price depends on an independently
known h. A common error in h scales m directly.

## 1 · What distinguishes the two volumes?

The [flat copy](VOLUME.md) replaces N by one and
H by NH, preserving X and every W. Even all
individual rim times and bearings then agree.
Carry an independent proper clock along the first
slow chord. In the stated dispersion the clock
rate relative to the rim is N²mH/E = Nz/γ₀.
Use the same reversal and read its accumulated
time at A. A clock whose frequency also varies
with H would need a separate calibration.

For this survey assume a round two-dimensional
boundary and three-dimensional spherical interior.
Write M and Mₛ for the light and slow time means
with density 2b. Use P for the carried time with
that density. Let J and Jₛ be the angle means with
density 3b². Angle questions require the actual
swept angle including winding. Define ⟨ ⟩ as
averaging with weight X³ dU. Integrating the
time and [angle](RIM.md) formulas over b gives

    J = 4 ∫ X³ dU,      M = RJ,
    a = u Mₛ/M = ⟨F⟩,    d = Jₛ/J = ⟨F³⟩,
    w = u γ₀ P/M = ⟨N g⟩,     g = F z,
    B = 3V/(4πR³) = (3J/4) ⟨N³⟩.

Here u is the first slow speed. Put κ = (uγ₀)².
Since z² = 1+κ(1−F²), completion of the square gives

    G² − g² = κ(F²−G/√κ)²,     G = (1+κ)/(2√κ).

Thus g ≤ G. Jensen gives **B ≥ (3J/4)(w/G)³**
for any positive lapse, without fixing H. In
particular at u² = 1/2 we have g² = 1−(F²−1)².
At a reference with N = H = 1 the first variation
of g then vanishes even if the tracer changes.
The normalized weighting of a constant also has
zero variation. Consequently

    δB = (3/4)(δJ + 3J δw).

This is a derivative at that reference with fixed
rim speed. It is not a finite variation formula
on the [de Sitter shell](../../../openwave/row_26/shell_readout.md).
Comparing two radii there also needs compatible
slices, a physical ruler and a surveyed exterior.

An optional upper bound uses .9 ≤ N ≤ 1.1.
Let D = d−3a+2 = ⟨(F−1)²(F+2)⟩ and C = 1/u.
The function (F+1)/√(F+2) increases up to C.
By the triangle inequality in mean square,

    ⟨G−g⟩ ≤ (κ/G)[√D (C+1)/√(C+2) + |1−G/√κ|]².

Call the right side L. Then ⟨N⟩ ≤ (w+1.1L)/G.
Use the secant of N³ from .9 to 1.1 at this
upper bound clipped to 1.1. The reader takes
interval endpoints throughout, including G's
minimum at κ = 1 if covered.

## 2a · What the controls gave

Use flat optical radius x with R = 1 and
dU = |dx|/x. Put Z = 1+.4x²(1−x²). The curved
control sets N = Z, H = 1. Its flat copy has
N = 1, H = Z. A third has N = H = 1.
For the first mass the [guide](../guide.py)
supplies .2945501582 in the chosen work unit.
The second input is .25. Both are supplied to
the simulator alone. Across all controls h = .15.

| Input and preparation | Inferred rim price | Normalized volume bounds |
| --- | ---: | ---: |
| Guide, constant flat | .2945455 to .2945547 | .99958 to 1.03095 |
| Guide, curved | .2945451 to .2945543 | 1.18480 to 1.32995 |
| Guide, varying on flat | .2945451 to .2945543 | .97153 to 1.12607 |
| .25, curved | .2499958 to .2500037 | 1.19421 to 1.33101 |
| .25, varying on flat | .2499958 to .2500037 | .97913 to 1.15367 |

The direct volumes are 1.222815 and one. For the
guide on the curved comparison, the predicted
third threshold rate is .2151793 to .2151802.
A measured .2151796 to .2151799 agrees. Repeating
the second setting fails in all panels. If the
clock on the flat copy runs faster by H, even
its carried reading agrees with the curved one.
Applying the proper-clock inference would then
falsely exclude the true unit volume. This control
uses exactly the same synthetic counts for identical
questions.

The [replay](return_clock.py) integrates each
first exit by solving for x at prescribed
√(W²−b²). For these controls m²/E² ≤ .5.
The logarithmic W slope exceeds .85 and
(x/W)² ≤ .5/.395. Each rim duration is therefore
below 8 and the angle below 2π. Both clock rates
on the slow copies are below one. Compare to
independent uniform thresholds on these ranges.
An [independent radial integral](test_return_clock.py)
agrees within 10⁻¹¹ on the test grid.

Each question uses 2⁵⁰ synthetic attempts and
the [same count bound](packet/PRICE.md) for this
panel. Intervals assume exact sine distributions,
clock calibration and booked increments. A real
launch would also have to establish the velocity
law. The [registered guide](CURRENT.md) fails a
necessary test of that interpretation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid
python -B -m "$p.return_clock" --raw
python -B -m "$p.current_clock"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_clock"
~~~
