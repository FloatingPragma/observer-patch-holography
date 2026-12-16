# What does the reflected charge cost?

[Observers](README.md) · [Walk and work](walk.py) ·
[Sampling and credit](read.py) · [Masks](recoil.py) ·
[Checks](test_survey_clock.py) · [Algebra](SurveyClock.lean)

## Two reflections

Use the [current detector](../current/LAW.md) J for the
moving tag with zero hold and missing directions inactive.
Set T = J†J and keep Λ = 6W where W = 24π/64 is the
full-star sum of neutral weights. Supply the [held costs](FIELD.md)
as the diagonal F and use the accepted rows

    K = [ sin F ]
        [ J cos F / √Λ ].
    S = K†K,    H = g(S),    g(s) = asin √s.

The accept flag after one count has effect S. A local
realization retains all failed arms. First split by the
held angle. On the continuing arm distribute amplitude
√(w/W) to each incident direction, keeping the missing
probability on a private wait. At both ends of a link
project onto the antisymmetric component including its
scalar phase. In the two directed outputs this gives
√(w/W) times the phased difference divided by two.
Keep the symmetric component as a refusal. Apply the
current projection and coherent combination of J divided
by √3 to these differences. This is contractive by
Cauchy and orthogonality of the residual. Keep the
defect output using the positive square root of the
missing norm operator at each site. This gives exactly
K on the accepted arms. A count includes those local
commands by declaration. Preparing the electric minima
on which the commands act requires separate resources.

Let A be the resulting isometry into the whole apparatus,
Q the acceptance projector and V = (2AA†−I)(I−2Q).
In one two-count comparison reverse the accept arm and
reflect about the loaded subspace. With X = I−2S,

    A†VA = X.

Writing R = I−2Q gives
V+V† = (2AA†−I)R + R(2AA†−I), so (V+V†)A = 2AX.
Consequently the compressed powers obey the Chebyshev
recurrence starting at I,X. On a column with firing
probability s and Sv = sv the jth return amplitude is
cos(2j g(s)). There is no intervening detector read.
The replay keeps all three outcomes at the final stop.
It obtains the return by repeatedly multiplying by the
actual rectangular outputs and their adjoint. A small
full isometry check evolves the other arms explicitly.

The paid generator uses the positive angle per count.
The two reflections by themselves supply both phase
signs. Paying the positive branch, supplying coherent
access to the selected line and identifying the angle
with work are additional choices. In particular a
common energy offset is absent by construction in this
branch. A phase difference on its own cannot fix one.

## Is the extra work positive when F varies?

Write S₀ = sin² F, D = S−S₀ ≥ 0, X₀ = I−2S₀.
For either symmetric contraction Y let R(Y,t) be the
inverse of I−tY. Functional calculus gives

    asin Y = ∫ Y R(Y,t) dμ(t),
    dμ(t) = acosh(1/|t|) dt / π,   −1 < t < 1.

Indeed integrate 1/(1−u y cos θ) over uniform θ from
0 to π, obtaining 1/√(1−u²y²) by the half-angle
substitution. Multiply by y and integrate u from zero
to one. The product t = u cos θ has the displayed density.
The finite spectra here lie strictly between the endpoints.
Since g(S) = π/4 − (asin X)/2, the resolvent identity yields

    H−F = ∫ R(X₀,t) D R(X,t) dμ(t).

Each integrand is positive even for noncommuting F and D.
For t nonzero it is (R(X₀,t)−R(X,t))/(2t). Inversion
reverses the positive order, and the order of the two
inputs reverses with t. At zero the integrand is D.
Thus the two effects F and (H−F)/2 lie between zero
and identity on this release. The detector choices give
a first mean for the held charge and twice the second
mean for the extra work. Their sum reads the positive
price. The extra includes the effect of spatial variation
in the field.

The second reader uses the response of two linear
circuits to the same input. It takes the cross product
of their kinetic currents. For a selected v, form Dv
from the outgoing kinetic rows alone. Use the measured
column norm s = ‖Kv‖² and verify ‖Sv−sv‖ below 10⁻¹¹.
Then the driven solution R(X,t)v is v/(1−t(1−2s))
on that column, while the held circuit is diagonal.
This shortcut fails the residual test for a generic
superposition. Integrate with t = ±sech u and weight
u sech u tanh u/π on u from 0 to 40. The tail has mass
below 3 × 10⁻¹⁶ and the integrand is bounded near t=0.
Orders 32 and 72 on four intervals agree within 10⁻¹⁰.
This is a numerical cross-check of the decomposition.
The two meters share the spectral pricing rule. Agreement
does not validate that rule against an independent clock.

For an empty input or a pair with opposite signs in
separate copies, load two selected columns from the
[work reserve](../../interchange/reserve.py). Charge
2E plus the common bridge bill. Keep unused credit and
a refusal flag. Test both endpoints of twice the meter
interval plus the bridge bill. The higher admits forward
and reverse, the lower only the empty input. Increasing
each price by the width of the one-column interval
blocks the higher credit. Opposite shifts leave both
decisions unchanged. The switch uses the spectra as
inputs and supplies no independent measurement of them.

## Which price does the survey support?

The [negative index calculation](../current/LAW.md) on S
uses a numerical cut .00059. Multiplying the proposed
factors back gives two negative weights, absolute row
error below 2 × 10⁻¹² and absolute product budget below
86. Even the conservative rounding allowance 10⁻⁹(86+32)
leaves the third eigenvalue above .0005898. The two
time-reversal partners have s near .0005387750644
and joint residual below 10⁻¹³. This checks the lowest
doublet of the numerical operator. The two field inversions
and a dense small example test the construction separately.
The changed return and changed routing use stationary
columns with residual checks only.

Predict the 16th and 32nd return probabilities from
the one-count interval, including interior extrema.
For a second holdout apply opposite phase gradients
q = (2/√3,1,2)/8. Average the two accept probabilities.
With x measured on the charged pair, the quadratic
increment is ⟨uv,(S−s)uv⟩ with u = q·x. Its error
is bounded by

    Σᵢⱼ |vᵢ Sᵢⱼ vⱼ| (uᵢ−uⱼ)⁴/24

plus a residual allowance, by the cosine remainder.
The tensor uses the signed coordinates. The final
phases use the optical readings. The interval
[.00189890,.00191462] covers the measured mean .00190189
for the three-path setting.

## Does the free response survive?

Test the [periodic relation](../bulk/CLOCK.md) through
the same position commands. Along each axis use X for
the reported coordinate with a rounded pilot centre
subtracted. For a stationary v with price E write Kₓ
for the second derivative of mean paid work after
multiplication by exp(iqX) at q=0. Then

    Kₓ = 2 ⟨Xv,(H−E)Xv⟩.

Use Bₓ = ⟨Xu,T Xu⟩/Λ on the constant neutral column u.
This is the coefficient of q² in the neutral firing
probability. On a repeating full star the free relation
is Kₓ tan E / Bₓ = 1. The test asks if this reading
survives the restrictions of the finite survey to 1%.

Measure two events on copies of v. A mask passes
amplitude X/M where M = max |X|. Let a be the pass
probability, c the joint pass and fire probability.
A neutral copy gives joint probability b = Bₓ/M².
The largest absolute row sum of S is below .402.
On that spectrum g is concave. Apply Jensen to the
normalized passed column to obtain

    Kₓ tan E / Bₓ ≤ 2a (g(c/a)−E) tan E / b.

Use the upper bounds for a,c and tan E outside the
subtraction, the lower bound for a inside c/a, and
lower bounds for E and b in the subtraction and
denominator. All refusals enter the joint counts.
The [dense check](test_survey_clock.py) evaluates
the full curvature independently. The inference uses
the specified preparation, masks and neutral reference.
It excludes a free response on this survey, without
requiring an interpretation of a scheduler step or an
infinite flight of the charged excitation.
