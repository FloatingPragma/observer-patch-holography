# Can motion weigh the added charge independently?

[Comparison](README.md) · [Contacts](transport.py) ·
[Relative readings](motion.py) · [Calculation](experiment.py)

## What moves?

Take the [calibrated paired moves](../README.md) and their
16 possible displacements d. An isolated neutral upper
reaches the other end of the two-link calibration with
probability r = 1/4. Use w = (π/4)r(1−r) for a single
change of mark and (π/4)r² for a double. Applying this
ratio to amplitudes is a design choice. On a complete
star the sum W of the weights is 3π/8. The sum of
w d dᵀ is (3π/32)I.

Each booking has copies + and −. For the register S_d
read the neighbour at displacement d on + and −d on −.
If the move is absent read the other copy at the same
booking. This reflection uses no extra surveyed position.
S_−d is the inverse since both endpoints of a real
move agree and a reflected attempt reverses on the
other copy. The two homes check every permutation.
There are 933 complete stars and 75532 missing attempts
on each copy. Replacing reflection by waiting retains
the constant input but the adjoint acting on the same
normalized input has norm .18191. This control loses the
pair of common constant modes.

Use the [two-channel response](../current/LAW.md) of
the transported tag. On the declared array, write

    P_d = (I+σ·d)/2,      Q = Σ w P_d (I−S_d).

Each P_d is positive because |d| ≤ 1. Opposite directions
have complementary effects. Since S_d† = S_−d,
the Hermitian part of Q is Σ w (I−S_d)/2, a positive
scalar Laplacian. Its zero vectors are constant across
all connected ports, by summing the squared differences.
Both Q and Q† kill these constants, so each kernel
consists of exactly the two tag columns. Also ‖Q‖ ≤ W.
Indeed the column of √(w P_d) has squared norm W/2.
Sandwich the direct sum of S_d between that column
and its adjoint and subtract from (W/2)I.

Take the [field matrix h](LOOP.md) with constant D = m.
The positive and negative bands come from diagonalizing
this local matrix. The filled negative band has a unique
many-body ray. Adding a lower in a positive constant
mode costs m and removing a negative constant mode
costs m. There are exactly two ways of each at this
price. At fixed winding and fixed extra charge every
further promotion costs at least 2m. This is stability
under the specified free Hamiltonian.

## Which packet and reference?

Let X = QQ†, E = √(m²I+X). Encode a B input v as

    Vv = (Q† [2E(E+m)]⁻¹ᐟ² v, [(E+m)/(2E)]¹ᐟ² v).

Multiplication gives V†V = I and hV = VE. The input
definition can equivalently use the polar isometry of
the projection of the B seats onto the empty band. It
requires a coherent band selector and its inverse.
Supply these operations. The detector reads the decoded
booking, copy and tag. An image of the undressed seats
would give a different signal.

The [clock](motion.py) launches the first tag on copy +
at report 0. Compare with the stationary addition on
the same number of filled seats. Two controlled arms
and a final inverse preparation give cosine and sine
rates (1+Re z)/2 and (1−Im z)/2 for

    z(t) = ⟨v, exp(−itD) v⟩,       D = E−mI.

Here D denotes the moving increment only. This
comparison cancels the phase of the entire reference.
On separate copies release a neutral tag from B with
the same Q and both rail prices zero. Its B return
amplitude is ⟨v, cos(t√X) v⟩ by even powers of the
two-rail matrix. Its transfer weights and spin response
are shared with the charged experiment by construction.
Measure the real quadrature against a held arm.

For every normalized input, with expectation on that input,

    ⟨X⟩ − ⟨D²⟩ = 2m ⟨D⟩.

This follows by squaring E. It identifies m when the
first moment is resolved. No standing or pair price
enters the [inversion](motion.py). A scalar offset on
all occupied seats leaves this inference unchanged.
The clamped controls demonstrate that the separate
[store test](LOOP.md) is necessary. For the charged
packet at 0 the calculated energy above the filled
reference is .630984. The field contributes
⟨m²/E⟩ = .003413, from the difference of the two
norms in V. The rest is transfer work. Forming that
packet from the stationary addition requires the extra
.603206 in mean work.

## Recover the moments and predict a fresh release

The frequency window is 0 to 1.2 radians per count
from the norm bound and electric settings. For each
angle θ put x = sin²(θ/2). On this interval

    θ² = Σ aₙ xⁿ,   aₙ = 2·4ⁿ/(n² binom(2n,n)),   n ≥ 1,
    θ = sin θ Σ (n aₙ/4) xⁿ⁻¹.

For the first expansion, y = 4 asin²√x satisfies
2x(1−x)y″+(1−2x)y′ = 4 with y(0)=0. Equating
coefficients gives a₁ = 4 and
aₙ₊₁/aₙ = 2n²/((n+1)(2n+1)). Differentiation gives
the second expansion. Both coefficient sequences
decrease. At order 16 bound the tails by
4x¹⁷/(1−x) and x¹⁶/(1−x). Expand the polynomials
in harmonics by convolution. Each first or second
moment uses measured harmonics through 16. Add each
coefficient one-norm times twice the Hoeffding radius
plus the stated numerical allowance, then divide the
positive intervals outwards.

Use report 1631 at count eleven on fresh copies.
Predict with the midpoint of the motion interval.
The absolute derivative of √(m²+s²)−m in m is at most
one, so the unitary changes by at most eleven times
the interval half-width in norm. The change in either
binary probability is no larger by pure-state trace
distance. Add the new sampling radius and numerical
allowances. The input booking and stop are
[reserved](PLAN.md) before the inference.

## What about a weak impulse?

From the uniform charge use the same coordinate phase
profile f on both copies. Let u be the uniform tag
column. The coefficient of t² in the mean extra energy
after exp(it f) is ⟨fu,D fu⟩, since Du = 0. Likewise
the neutral squared frequency gives ⟨fu,X fu⟩.
For all real combinations of the three positions the
ratio of twice the rest price times the first response
to the second is between .1965 and .2082. This rules
out dropping the second moment in that experiment.
Retaining ⟨fu,D² fu⟩ gives 1/36 along all three
generalized eigenvectors to 10⁻¹². Small amplitude
need not mean small occupied frequencies on a finite
irregular guide. These results establish a spectral
relation on registered comparisons. They do not prove
a relativistic dispersion in physical distances.

## Numerical scope

The field and motion laws give exact operator identities.
Use 800 Chebyshev nodes on [0,W²] for functions of X.
On the ellipse in the scaled variable of parameter
ρ = 1.036 the left endpoint exceeds −.00045 in X.
For m ≥ .025 the root is analytic there. Writing
X = W² cos²(z/2) gives |Im √(m²+X)| ≤ W sinh(log ρ/2)
since adding m² only decreases the imaginary magnitude.
The maximum modulus of each phase through count 16
is below 1.42. Laurent expansion on the circle of
radius ρ bounds coefficient j by 2·1.42 ρ⁻ʲ.
After folding the discarded cosines onto the node
grid the interpolation error is at most twice their
absolute sum, below 10⁻⁹. Neutral evolution uses
20 Taylor terms per count. The unitary remainder
is at most W²¹/21! per step. Allow 2×10⁻⁸ for numerical
rates. A [dense test](test_polarization.py) compares
the full positive subspace and exact matrix exponential
on a small star. The allowance includes floating point
roundoff by comparison, without a machine interval
proof on the full array.
