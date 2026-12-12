# Two shape-preserving motions suffice

Two independent ways to move a surveyed sphere while keeping its spatial
second fundamental form zero to first order force **Λ A = 12π** under
the hypotheses below. Two stations can certify independence. The
shape condition must hold on the **whole** surface. A third independent
motion, an assumed round geometry and an identified horizon are unnecessary.

[Experiment design](DESIGN.md) · [Lean checks](Pair.lean) ·
[Vacuum and stress convention](../vacuum_source/README.md)

## What observers have to establish

* Use a common reconstructed, smooth, time-symmetric spatial slice of a
  four-dimensional Einstein vacuum. Its extrinsic curvature vanishes and
  its scalar curvature is 2Λ, with a single constant Λ and a qualified
  stress zero. Only this spatial scalar constraint enters the proof.
* Survey a smooth, connected, closed, two-sided surface Σ of sphere
  topology, with proper area A, in this slice. Its spatial second
  fundamental form II vanishes. Choose a consistent unit normal n.
* On the same ambient metric compare two infinitesimal deformations.
  Let f and g be the signed **proper normal velocities** at each marked
  station per unit of their respective settings. Each derivative of
  the full tensor II vanishes. For example, station pairs can compare
  the transported normal against the local normal along short surveyed
  tangent segments, then compare those readings as the setting changes.
  One needs all components, including shear. Tangential relabelling
  contributes the Lie derivative of the initially zero tensor.
* At stations P,S the measured determinant
  f(P)g(S) − f(S)g(P) is nonzero. A fixed invertible mixing of the
  two settings and nonzero station gains preserve this rank test.
  Spatially varying gains must be calibrated before taking derivatives.

The exact theorem presumes smooth fields over Σ. A finite instrument
needs a structural transfer to this domain or an appropriate error
theorem. The result fixes Λ in area units. The separate identification
of A with the calibrated Level 202 area is needed for the quoted SI
prediction. No signed electric reading is assumed to be a distance.

## Proof in a local frame

Use the curvature convention R(u,v)w = K(⟨v,w⟩u − ⟨u,w⟩v) on Σ.
Let M(u,v) = ⟨R³(u,n)n,v⟩ be the symmetric normal curvature form of the
slice, and K the intrinsic Gaussian curvature. The Gauss equation and
the vacuum constraint give

    K + tr M = Λ.

Take II(u,v) = ⟨∇³ᵤ n,v⟩. In a normal variation with velocity h n the
normal changes by −grad h. Commuting the variation derivative with the
tangent derivative of n adds R³(h n,u)n. The remaining products of II
vanish. Hence II′ = −Hess h − h M, giving the same equation

    Hess h = −h M,     h = f,g.

Along any curve the values (h,grad h) satisfy a homogeneous first-order
linear system. Zero data propagate by uniqueness. The measured determinant
therefore implies the two value-and-gradient pairs are independent at
every point.

Put X = f grad g − g grad f. Its covariant derivative has components
fᵢgⱼ − gᵢfⱼ, so X is Killing. Some point has X=0. Indeed, if (f,g)
never vanished together, its angle would lift to a real function on the
simply connected sphere. At an extremum the differential
(f dg − g df)/(f²+g²) vanishes. At any zero of X independence of the
two pairs forces f=g=0, and their gradients are then independent.
Consequently all zeros are isolated.

Where q = |X| > 0 choose orthonormal e₁,e₂ with e₂ = X/q. Subscripts
denote derivatives in this frame. Write θ = q₁/q. Skew symmetry gives

    q₂=0,   ∇₁e₂=0,   ∇₂e₁=θ e₂,   ∇₂e₂=−θ e₁.
    f g₁−g f₁=0,   f g₂−g f₂=q,   f₁ g₂−g₁ f₂=θ q.

These imply h₁ = θ h for both motions. Now commute the two derivatives
of grad h using the Hessian equation. For j=1,2,

    0 = h [(∇₂M)₁ⱼ − (∇₁M)₂ⱼ]
        − h₁ (M₂ⱼ−K δ₂ⱼ) + h₂ (M₁ⱼ−K δ₁ⱼ).

Multiply the g equation by f and subtract g times the f equation.
This leaves q(M₁ⱼ−K δ₁ⱼ)=0. Thus M is diagonal with entries K and
L=Λ−2K. Use j=2 again, choosing h nonzero at the point. Since
(∇₂M)₁₂ = θ(K−L), the equation becomes

    h [θ(K−L) − L₁] = θ h (L−K),     K₁ = θ(Λ−3K).

K₂=0 because the Killing flow preserves K. For D=Λ−3K and Q=|X|²
this proves along any smooth path, where Q is nonzero,

    D′ = −3ψ D,    Q′ = 2ψ Q,    ψ = θ ⟨path velocity,e₁⟩.

The derivative of the smooth quantity **D² Q³** vanishes there and
also at every zero of Q by the product rule. It is constant on Σ and
zero at a zero of X. Thus Λ=3K at every regular point and everywhere by
continuity. Gauss–Bonnet gives Λ A = 3 ∫Σ K dA = 12π.

## Check in polar coordinates

At a common zero p the derivative of X is an invertible skew map.
Its flow fixes p and rotates all initial directions. In geodesic polar
coordinates from p the pullback metric is dr² + a(r)² dφ² on regular
sectors. The signed angular Jacobi coefficient satisfies a(0)=0,
a′(0)=1 and a″=−Ka. Along each radius X is a fixed nonzero multiple
of the angular Jacobi field. The commutator above gives Mᵣᵣ=K there.
Both motions therefore solve the same radial equation as a and vanish
at p. After a constant change of basis they are a cos φ and a sin φ.
Their angular Hessians give L a² = 1−a′². It follows that

    [a(1−a′²−Λ a²/3)]′ = a′(1−a′²−2a a″−Λ a²) = 0.

The pole sets the integral to zero, so L=Λ/3 and K=Λ/3 wherever
a≠0. This argument uses the exponential map locally only. It works
on every regular sector even if two directions reach the same point.
The signed Jacobi coefficient continues along each complete geodesic
and its zeros are isolated by uniqueness. The polynomial identity
extends across them by continuity. Compactness and connectedness let a
geodesic from p reach every point.

## Checks that can fail

* On a great sphere of a spatial three-sphere of radius R, tilting its
  hyperplane in two independent directions gives the first two
  coordinate functions. Each Hessian is −h times the surface metric
  divided by R². Two orthogonal equatorial stations give a nonzero
  determinant and Λ=3/R².
* In the time-symmetric product of a line locally with a round sphere
  of radius R (the Nariai slice), translating the sphere gives one
  nonzero motion. M=0 and every solution is constant, as follows from
  the trace equation on a closed surface. The determinant vanishes and
  Λ A = 4π. Even arbitrary normal motions preserve the **induced metric**
  to first order here because II=0. Comparing only intrinsic lengths or
  areas would admit a spurious pair.
* Dropping the constant scalar constraint also breaks the conclusion.
  In dr² + a(r)² dΩ² on 0 ≤ r ≤ π take a=sin r (1+ε sin²r), with
  0 < ε < 1/6. The odd smooth pole expansions have unit leading slope.
  Rotating an equatorial great circle in each orbit gives two independent
  motions of a totally geodesic sphere by isometries. Yet its curvature
  −a″/a is 1−6ε at a pole and (1+3ε)/(1+ε) at the equator.

Lean checks the rank and frame algebra, propagation given the mean
value theorem's secant, the polar identity, the area conversion and the
product control. The geometric variation, commutation, regularity and
observer identifications are stated and argued here. Run from the
repository root.

~~~sh
cd Lean
lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface/Pair.lean
~~~
