# Can an active contact imitate a different depth?

**A final charge measurement and the first signed
electric change separate the transfer from its duration.**
For one live AB contact followed by free field writes
these two records let the holder recover the late
response from the live experiment itself. Dividing by
the final charge change alone gives the wrong response
in all 48 controls.

[Pulse preparation](../../../../../../../../../openwave/row_26/q_live_ruler.md) ·
[Split comparison](../../../../../../../../../openwave/joint_field/FIRST.md) ·
[Calculation](live.py) · [Independent integral](test_readings.py)

Use the four Q closures and opposed pulses on the
[registered patch](README.md). Activate only A→B for
one electric factor before the magnetic shear. Subtract
the corresponding parked control on each copy. Take
half the positive-minus-negative difference. The
holder at A records the resulting charge change n
in thirds and signed electric history lₖ on AB from
the end of the contact. Set t equal to the integrated
accumulated current in that electric factor. This is
a mean on the same copies. No intermediate detector
of the exchange is needed.

## Two contributions to the subsequent history

Let e denote unit current on AB, C face by seam
incidence and D = CᵀA⁻¹C/9. During the electric
factor the source changes the electric mean by n e
and the face mean by −t A⁻¹Ce/9 in the registered
shear units. Adding the face differences back gives
electric change n e − t D e. Thus the joint mean
equals n−t times an electric impulse before a free
step plus t times the same impulse after one step.
The statement concerns linear means. A mixture of
these two preparations need not have the same joint
state or the same variance.

Write yₖ for the free unit electric history on AB.
All subsequent operations on the difference are linear
free updates. Therefore

    lₖ = (n−t)yₖ + t yₖ₊₁
    t = (n−l₀)/(1−y₁).

The local drop 1−y₁ comes from the signed free launch
in [the archive-based apparatus](../load.py). It is
positive at AB. Summing the shifted series gives

    c = (1−z)/z
    U = (1−z) Σ zᵏ lₖ
    R(v) = (n−U)/(n+c t).

Use both memory settings of [the surface test](README.md)
and difference the recovered R values. This uses no
assumption that a charged contact has the same exposure
as a final sharp transfer. Another live contact during
the subsequent history changes the equations.

## What precision does the inverse need?

For charge and electric error δ each, use Δt = 2δ/(1−y₁)
and Δb = δ+cΔt on the denominator b. With N entries
the error on U is at most

    ΔU = δ + √(3/2) zᴺ (|n−t|+|t|+δ+2Δt).

This uses measured n,t and the [free mode bound](../EXTERIOR.md).
For |b| > Δb the radius on the inferred response is
(δ+ΔU+|R|Δb)/(|b|−Δb). An unresolved denominator gives
no reading by this inverse. The charge-only comparison
also requires nonzero resolved n. Assume absolute
mean resolution 10⁻¹⁰ on 1,152 entries and on n.
The exercise gives no trial count for obtaining that
precision in a laboratory.

The input detuning uses the four signed AB means
−161/162, −77/162, 239/162 and 323/162 from the
[launch checks](../../../../../../../../../openwave/row_26/test_q_live_ruler.py).
Each has both pilot signs and Gaussian electric widths
3, 6 and 30. For jump J = 4 on AD and AC or −4 on BD
and BC, use g = π/4 and ω² = g²+[J(E+J/2)/108]².
The transferred fraction at exposure u is
(g/ω)² sin²(ωu). Integrating from zero to one gives
(g/ω)²[1−sin(2ω)/(2ω)]/2. Multiply both answers by J
and form the signed averages. Direct time quadrature
and an independent Gaussian order check the integral.
The AC minus AD change of the uncorrected tree reading
agrees with the three reference values to 10⁻¹⁰.

Apply these profiles to the link and face shears on
all four [extensions](README.md). Each recovered
S(1/256) lies within its radius of the static matrix
calculation at the two positive rates. The largest
absolute discrepancy is below .000032. Dropping the
integrated term in the denominator misses by more
than .134 throughout.

For AD, AC and BD the propagated radii are below
.000286. They distinguish all four controls on each
preparation. For BC the absolute signed charge is
below .000012 and the radii range from .01035 to
.02430. The plate and layered intervals overlap at
every tested width. Keep that pair tied on BC.
These are tests of a single supplied live interval.
The Gaussian line proof uses its stated preparation,
and does not transfer from recovery of first moments
alone.
