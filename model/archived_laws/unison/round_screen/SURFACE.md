# A round comparison surface for Unison Arc

**2a · Conditional field prediction.** For each fixed angular degree ℓ, the
[pinned operator](law.py) at the [planned](PLAN.md) unit gap setting has a
group of 2ℓ+1 frequencies approaching
`√(3/2) (ℓ+1/2)/R` with relative error `O(4^−L)`. The bound concerns the
homogeneous response. A record comparison must still identify the bands,
the clock conversion and the effect of preparations, kicks and readout noise.

## Inputs to the comparison

[Home 0's inbox](../observer.py) supplies the incidences of the triangular
homes. The argument assumes the ordinary equal subdivision of an icosahedron
into N = 20n² triangles, n = 2ᴸ. The twelve degree-five corners serve as
landmarks. At corner x the numerator of parent barycentric coordinate i is
`max(n − distance(x,i), 0)` in corner hops. Each step changes this numerator
by at most one and a shortest route within a parent face attains the bound.
Outside the faces touching i, reaching i takes at least n steps.

[The chart](geometry.py) chooses regular parent faces, radial projection and
radius R = Cn, where C² = 5√3/(4π). Thus 4πR² equals the area of N flat
unit-side triangles. The actual inscribed mesh has smaller area. These are
supplied conventions. After the n-hop label exchange each chord length uses
only two labels and each stiffness uses the two incident triangles. A
comparison frame is unnecessary for the operator. This refinement changes
the weights of [the original law](../SPEC.md). Its earlier readings supply
the mesh, with no evidence yet from those readings for this choice of metric.

## A uniform bound at every level

First work on the parent of circumradius one. Adjacent unit vertices have
inner product c = 1/√5. Its side is e = √(2−2c) and the distance of a face
plane from the origin is d = √((1+2c)/3). Before projection each small side
has length b = e/n. Write rᵢ = |xᵢ| ∈ [d,1] for a vertex on this plane.
The in-plane derivative of the radius has norm at most √(1−d²). Hence

    |xᵢ/rᵢ − xⱼ/rⱼ|² = (b² − (rᵢ−rⱼ)²)/(rᵢ rⱼ)
                        ∈ [d² b², b²]/(rᵢ rⱼ).

Two sides of one triangle share a vertex, so the ratio of their squared
lengths is at most d⁻³ < 2. Every triangle is acute and all cotangents are
positive. Twice the unit chordal area is at least the absolute determinant
of the three projected vertices, since the chord plane is at distance at
most one. The determinant is d√3 b²/(2r₁r₂r₃). Dividing by the upper bound
for the opposite side and restoring radius R gives every altitude at least

    a₀ = C d e √3/2 > 0.6007.

Let M be the diagonal of `area` and W the graph Laplacian with edge
coefficients `weight`. On a triangle of physical area A the contribution to
Mᵢ is 2A/(3√3). The two incident half-cotangent contributions to Wᵢᵢ sum to
√3 A/aᵢ², since the nodal hat gradient has magnitude 1/aᵢ for altitude aᵢ.
The row sum of absolute values in M⁻¹W is twice the diagonal. Similarity
therefore gives the bound for the pinned mass-normalized operator

    K = M⁻¹ᐟ² W M⁻¹ᐟ² + m² I,          m² = 3/(8R²),
    0 < λmin(K) ≤ λmax(K) ≤ 9/a₀² + 3/(8C²) < 25.486.

The symmetric kick–drift–kick update of a mode λ has determinant one and
trace 2−h²λ. At h = 1/3 every mode lies strictly inside 0 < h²λ < 4.
This ensures oscillatory homogeneous dynamics at each level. It gives no
energy bound for arbitrarily many noisy writes.

## Fixed eigenvalues on the unit sphere

Scale the chord mesh back to unit radius. Its longest edge is bounded by
δ = e/(nd). For continuous piecewise affine u let E be the integral of
|∇u|², B the integral of u² and Bₗ the sum of triangle areas times the mean
of the three squared nodal values. Direct integration gives

    0 ≤ Bₗ − B = Σ_T (area(T)/12) Σ_{ij in T} (uᵢ−uⱼ)² ≤ δ² E/4,

where each of the three sides is counted once per triangle. Write μⱼ for
the ordered eigenvalues of E/Bₗ starting at j = 0. The two scalings of W and
M above give exactly `R² λⱼ(K) = (3/2) μⱼ + 3/8`.

Radial projection takes the chord mesh bijectively to the sphere. Each
triangle spans the same cone as its unprojected parent subtriangle. Its
plane distance D satisfies D ≥ q = √(1−δ²/3), since the circumradius of an
acute triangle is at most its longest side divided by √3. At radius r the
two tangential stretch factors are 1/r and D/r², with D ≤ r ≤ 1.
For the lifted function on the sphere this gives

    q E ≤ Eₛ ≤ E/q,                 q B ≤ Bₛ ≤ B/q².

Apply min–max to the lifts of the first j+1 discrete modes. On their span
B ≥ (1−δ²μⱼ/4) Bₗ. Thus for the sphere eigenvalue Λⱼ,

    μⱼ ≥ q² Λⱼ / (1 + q² δ² Λⱼ/4).

If δ²μⱼ/4 ≥ 1 the last bound already holds trivially.

Conversely interpolate the first j+1 spherical harmonics at the vertices.
For any unit L² combination f their radial extension has uniformly bounded
second derivatives on the mesh annulus, with a constant depending on j.
Taylor expansion gives nodal interpolation error O(δ²) in value and O(δ)
in gradient, using the altitude bound a₀/R for the hat gradients. After
lifting, the error v has the same orders in L² and gradient norm. Hence
Bₛ(f+v) = 1+O(δ²) and Eₛ(f+v) ≤ Λⱼ+O(δ²), since the cross term is
2⟨−Δf,v⟩. The interpolants remain independent for large n. Using
E/Bₗ ≤ q⁻³ Eₛ/Bₛ on their span proves μⱼ = Λⱼ + Oⱼ(n⁻²).

On S², Λⱼ = ℓ(ℓ+1) for ℓ² ≤ j < (ℓ+1)². The added pin completes the
square, including the constant mode. The actual step frequency
`2 asin(h√λ/2)/h` has the same relative order of error for fixed ℓ.
The result allows splitting within a finite group. The error constant depends
on the degree. The full observer record requires its own comparison.

[Tests on received levels 0–3](test_geometry.py) check the unpinned maximum
eigenvalues 11.397, 10.554, 11.800 and 13.733, independent assembly in the
comparison frame, and invariance under relabeling and reversal of face order.
