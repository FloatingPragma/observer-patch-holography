# Can a plane see the charge as the volume grows?

For the [clamped preparation](README.md) two quantities have
different size dependence. The charging cost divided by κ
has a positive finite limit when κ goes to zero first.
The **initial loss of the normalized surface signal grows
as log L** on cubes of side L. A finite rest frequency
does not settle whether a plane can identify a stable
carrier in a large sample at fixed κ.

[Leading cost](bands.py) · [Visible weight](visibility.py) ·
[Protocol](VISIBILITY.md) · [Two-layer test](COUNTER.md)

## Generator and observer convention

Use the [filled signed current and gradient work](../PLANE.md)
on N periodic cells. Denote the free symbol by h(k),
its positive energy by ε and its unit four-vector by b.
Write c = √(2/3). On the four paths x,y,x−y,z let
R = (1/3,1/3,1/3,c) and let v be the three-component
coefficients of the four sines in h. With β the even
matrix, the site term is (1+c)β. A forward hop has

    Tⱼ = (−Rⱼβ + i vⱼ·Γ)/2.

Use the adjoint on return. A depth phase u multiplies the
forward hop by exp(iu). Each hop also translates the
oscillators. The remaining terms are V and Σω n.

For clarity fix Fourier conventions. At pitch k = (x,y,z)
the five links have incidence [D,sI], with rows of D
equal to (1,1,1) and −(1,exp(−ix),exp(−iy)), and
s = 1−exp(−iz). For path pitches θ = (x,y,x−y,z)
the horizontal paths use rows

    Aⱼ = eₐᵀ − exp(iθⱼ) e_bᵀ,    (a,b) = (1,0),(2,0),(1,2).

The depth row selects the vertical up link. These rows
pair with the travelling field exp(ik·r). In the
conjugate incidence convention each has just the two
required endpoint charges. Use an orthonormal mode m
in the following link subspaces.

* The horizontal subspace is ker D with zero vertical
  part. Set f = 9−|1+exp(ix)+exp(iy)|². Its two field
  strengths are f/9 and 2|s|²/3.
* For each unit eigenvector l of DD† with λ > 0 use
  (s D†l/√λ,−√λ l)/√(λ+|s|²). The strengths are
  0 and 2(λ+|s|²)/3.

These vectors are orthogonal to the gradient. At x=y=0
the horizontal space has dimension two. At total zero
omit its two static contrasts and the uniform vertical
field. Keep the opposite-owner vertical mode. For each
positive oscillator let a,b′,d′,e be the entries of the
[two-step field matrix](../../modes.py) with strengths
p,q. Use the principal angle ω and
η = −d′/[(p+q) sin ω]. The electric shift has squared
coherent amplitude κη|Aⱼm|²/N in this travelling mode.
Conjugate pitches may equivalently be written as real
sine and cosine modes with commuting translations.
Rotate each oscillator phase once so that a real
translation is D(α) = exp[α(a†−a)]. The vacuum overlap
is exp(−‖α‖²/2). This fixes the coupling, including
the relative phases between paths.

## What happens at small price?

At each fixed volume the free low group is the occupied
negative sea, empty waves and the four zero slots with
two occupants for neutral or one or three for charged.
There is a positive gap to its complement. Put u = κs₀.
Subtract a common scalar. The leading operator in this
group divided by κ is

    μ dΓ(β) − c s₀ dΓ(Γ₃) − h₀ dΓ(Γ₃)²
    μ = μ_L + μ_A + μ_J
    μ_L = Σ G(k)b₄(k)/N
    μ_A = Σ η Rⱼ |Aⱼm|²/(2N)
    μ_J = −Σ_{k≠0,m} η tr[β J† h(k) J]/[4N ε(ε+ω)]
    J = Σⱼ (Aⱼm)(exp(−iθⱼ)Tⱼ−Tⱼ†)
    h₀ = 1/(2π√3 N).

Here dΓ sums over the occupied zero slots. The gradient
compression gives μ_L. Vacuum contraction attenuates
each hop, giving μ_A. For the other second-order term
the first translation creates one quantum. With one
zero endpoint the intermediate cost is ε+ω. The two
possibilities are a filled zero slot going to the empty
positive band and a filled negative band going to an
empty zero slot. The vacancy factor in the second
term reverses its one-body sign after removal of a
constant. Summing conjugate momenta gives the difference
of the positive and negative projectors, h/ε. This
yields μ_J. A transition with neither endpoint at zero
is common to all groups.

For the matrix form, J is a linear combination of four
Clifford matrices. Its sandwich with h contains vectors
and antisymmetric triples. Pair k with −k. After
removing a common i, the spatial coefficients of J
conjugate and its even coefficient changes sign under
conjugation of the pitch. The spatial components of b
are odd. Vector coefficients are real and triple
coefficients imaginary by Hermiticity. Thus the spatial
vectors and the triples containing β cancel. The
remaining spatial triple changes sign under depth
reflection, which reverses Γ₃ and the vertical field.
Only β survives. [The calculation](bands.py) also checks
the whole matrix for each wave family.

At k = 0 the optical oscillator has ω = 2π/3, η = 1/√3
and squared up projection 1/2. Its zero-slot current
is i c Γ₃/√2 up to phase. The diagonal sea current
sums to zero by pitch reversal. Eliminating this quantum
gives the square of the *total* zero-slot current with
coefficient −η c²/(2Nω). Dropping this term changes
even the limiting response at fixed volume.

For the expansion, translations need not converge in
operator norm. On the oscillator vacuum the Taylor
remainder to second order in √κ is O(κ^(3/2)) by the
finite sixth moment of the quadrature. On the free
complement the difference times (F+1)⁻¹ is O(√κ)
by |exp(it)−1| ≤ |t| and the creation and annihilation
bounds. At fixed size the complementary resolvent thus
converges in norm near the free low group. Eliminating
that block gives the displayed leading matrix. The same
bounds hold for s₀ in a bounded complex neighbourhood.
They allow differentiation of the isolated group mean
with respect to s₀ by a contour around that group.
The comparison for a doublet uses its mean unless a
symmetry keeps its energies equal. On two planes the
[parity argument](COUNTER.md) proves equality.

In odd filling the lowest scaled energy is
−h₀−√(μ²+c²s₀²). In neutral filling take one slot
of each spin and reverse the sign of the second rail
for one spin. The operator becomes the sum of two
identical two-level generators with interaction
−h₀(X₁+X₂)². Same-spin fillings and the antisymmetric
combination have energy zero. On the symmetric basis
of both positive, mixed and both negative rails at
zero drive, the end diagonals are ±2μ−2h₀, their
off-diagonal is −2h₀ and the middle diagonal is −4h₀.
The drive connects each end to the middle with magnitude
√2 c|s₀| and equal sign. Put r = √(μ²+h₀²). The
minimum is −2h₀−2r. The squared sum of the two end
components is 1+h₀/r. Thus the leading readings are

    W(0)/κ → w = h₀ + 2r − μ
    W(0) W″(0) → w c² [2(1+h₀/r)/(r−h₀) − 1/μ].

| Periods | Gradient μ_L | Vacuum μ_L+μ_A | Full w | Response product |
| --- | ---: | ---: | ---: | ---: |
| 1 × 1 × 2 | .087500 | .512889 | .618566 | .973134 |
| 1 × 1 × 3 | .128300 | .718385 | .835569 | .801695 |
| 2 × 1 × 2 | .173958 | .763699 | .886536 | .759269 |
| 2 × 2 × 2 | .217188 | .889104 | 1.021586 | .705272 |
| 3 × 3 × 3 | .241576 | .982485 | 1.109625 | .676972 |
| 4 × 4 × 4 | .248217 | 1.015207 | 1.140554 | .670877 |
| 32 × 32 × 32 | .256005 | 1.061766 | 1.189180 | .666675 |

On two planes direct K = 2 comparisons at κ = 1/192
and 1/384 give slopes .619726 and .619146 and products
.972664 and .972897. The slope at 1/12 lies between
.6276 and .6482 by the [full certificate](COUNTER.md).
The small-price value is outside this range.

To bound μ from below write J = i j·Γ including the
even entry. The β component of J†(b·Γ)J equals
2 Re[j₄* (b·j)] − b₄ |j|². It is at most |j₄|²/b₄
by [completion of squares](Waves.lean) for each real
component. Cauchy gives

    |j₄|² ≤ Σ Rⱼ |Aⱼm|² · Σ Rⱼ sin²(θⱼ/2)
          = Σ Rⱼ |Aⱼm|² · b₄ ε/2.

Thus a negative virtual contribution removes at most
ε/(ε+ω) of the corresponding attenuation. The gradient
sum is positive for nontrivial boxes. Near zero pitch
G is O(|k|⁻²), the soft η are O(|k|⁻¹) and ε is
comparable to |k|. The summands before division by N
are bounded by a constant times 1+|k|⁻². The contribution
of a ball of radius δ on cubes is O(δ) by shell counting.
Away from zero the summed projectors have at most
measure-zero discontinuities. The Riemann sums converge
to a finite positive integral. Since h₀ tends to zero,
the limiting product is c² in this order of limits.

## How much weight actually reaches the plane?

On one plane coherently address a normalized uniform
horizontal orbital. Use each of the four ports in turn.
For each port sum the addition and withdrawal probabilities
into the **entire** low charged group, then average the
four sums. Count blocked outcomes in the denominator.
Multiply by the depth L. Every low state has total
momentum zero, since the free sea fills each nonzero
pitch twice and translations preserve the isolated
group. Only the zero-pitch component of the plane
operator reaches it. Its amplitude is 1/√L. Hence the
normalized reading is exactly the corresponding
zero-mode transfer weight and equals one at κ = 0.

Write that normalized reading as 1−κD+o(κ). To see the
loss use the full zero-mode creation and annihilation
operators. Their squared norms sum to one on every
normalized input by the canonical anticommutator.
To first order in √κ the amplitude outside the low
group is the difference of the one-quantum corrections
on the two sides of the transfer. Free zero-slot
creation commutes with the free generator. It maps
each complementary free energy into the same energy
in the adjacent filling. The two terms therefore use
the same inverse energy. What survives is the commutator
of the linear hopping change with the transfer. All
spectator pairs cancel. The created orbital has column
J in the positive projector, the removed orbital the
adjoint row in the negative projector after reversing
the pitch. The projectors sum to identity. At zero
pitch sum the two zero-slot outcomes by the same
anticommutator. The answer is independent of the
choice of neutral vector within the low group,

    D = Σ η tr(J†J) / [4N (ε+ω)²].

The optical term is finite. For the two soft polarizations
put ρ² = [x²+y²+(x−y)²]/9 + 2z²/3. Both have
ω = ρ+O(ρ²), η = 1/ρ+O(1) and ε = ρ+O(ρ²).
For a horizontal contrast the map from the link vector
to the odd current has squared singular values 1/3,
by multiplying the three differences by the sine
coefficients. The symmetric vertical direction has
squared current c²/2 = 1/3. The two soft vectors
lie in these three directions up to O(ρ), since the
uniform horizontal and opposing vertical components
are gapped at zero. Thus their combined integrand
is 1/(6ρ³)+O(ρ⁻²).

On cubes the quadratic form for ρ has determinant
2/81. Integrating between radii of order 1/L and one
gives

    D = [3/(4√2 π²)] log L + O(1).

For the bounded sum-integral error, outside a fixed
number of mesh cells around zero the derivative of
ρ⁻³ is O(ρ⁻⁴). Summing cell errors gives a constant
times L⁻¹ times the integral of r⁻² from 1/L to one.
The excluded cells contribute O(1) after normalization.

| Side | Horizontal | Mixed acoustic | Optical | D | Increase per log side |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | .031108 | .030970 | .009295 | .071374 | |
| 8 | .047576 | .046874 | .008700 | .103151 | .045845 |
| 16 | .065635 | .064906 | .008681 | .139222 | .052040 |
| 32 | .084107 | .083403 | .008681 | .176191 | .053334 |
| 64 | .102689 | .101998 | .008681 | .213368 | .053635 |

The asymptotic coefficient is .053734. The independent
[two-plane calculation](visibility.py) predicts .04485556.
At 1/1536 the six low neutral vectors give .04484975 to
.04486215 with K = 2. Turning off wave translations
gives a vanishing slope, since then the first leakage
amplitude is O(κ). No fixed-price disappearance theorem
follows from the growing derivative. A larger volume
also changes the energy resolution required to separate
the whole low group. The face averaging, available
depth and common period are hypotheses of this test.
