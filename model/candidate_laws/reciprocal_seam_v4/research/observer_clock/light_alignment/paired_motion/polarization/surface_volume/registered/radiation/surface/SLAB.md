# What depth do observers infer from the boundary?

**Two boundary readers each recover the length of the
uniform tail from a uniform pulse. The inferred length
predicts three spatially varying responses.** Under the
specified refinement, the measured normal response
converges to that of a three-dimensional slab.

[Reserved comparisons](https://github.com/FloatingPragma/observer-patch-holography/commit/f9be0c827d936e5b1b68106252706f06bdd2478f) ·
[Boundary experiment](slab.py) · [Failure controls](test_readings.py) ·
[Two surface records](MEMORY.md)

## Which records are needed?

In a separate experiment give observer 0 and home
1597151106 access to the opposite boundaries of the
**uniform** part eliminated in the [memory rule](MEMORY.md).
The two adjacent copies there are separated by d = D−2
links. Supply the triangular stencil, bilateral control,
step unit ε = 1/n and horizontal period 4n. The two
holders agree on the pulse and the count of field writes
on their own copies. The extra interface and its units
are design choices. The two local AB and R recordings
alone do not give access to these actuators.

Use equal boundary impulses, one at the first write and
zero thereafter. In each preparation use the real
horizontal mode with angles εk, where k is π/2 times
a specified integer pair. Use the seam units of the
[face update](../../../../../../../../../openwave/row_26/face_balance.py).
The inward electric change is the boundary value less
the adjacent value. Thus each holder reads that adjacent
value hₜ by subtraction. On the right reverse the seam
sign. The generator updates the actual vertical electric
links. The sum of the horizontal changes is g times
the local face value on this mode. This avoids
enumerating all sites in the plane.

The first response h₁ on the uniform preparation measures
the gain α. In this construction α = 1/(9A) = 1/12,
since ordinary vertices here have degree eight. With
memory factor z = exp(−εs), the observed sum obeys

    H = Σ hₜ zᵗ = cosh((d/2−1)η) / cosh(dη/2)
    2(cosh η−1) = g(εk) + 2(cosh(εs)−1)/α.

Indeed the two consecutive field writes give the
[vertical recurrence](MEMORY.md). Equal end values fix
the displayed cosh profile. At fixed η > 0, H decreases
strictly with d ≥ 2. At fixed d ≥ 2 it decreases with
η since a tanh(aη) increases with a ≥ 0. The continuous
inverse on this branch is

    d = (2/η) atanh((cosh η−H)/sinh η).

Use only the uniform return at s = 1/4 to determine d.
Bound η by the two gain endpoints. Pair the upper H
and upper η for the lower length, both lower values
for the upper length. Require a single admissible
integer d ≥ 3. Predict H at s = 1/2 for indices (1,0),
(1,1) and (1,−1). The first two test a triangular
symmetry. The third changes the horizontal eigenvalue.
The infinite tail would give exp(−η).

## Resolution and controls

Use 10⁻¹⁰ absolute allowance on each rounded reading.
For a first omitted term m = 160n+1 the allowance on
the sum is

    10⁻¹⁰/(1−z) + zᵐ[m/(1−z)+z/(1−z)²].

The driven interior has first vector α times the two
endpoint unit vectors. Its free sine multiplier has
magnitude at most t at write t, by summing t unit
phases. Frequencies are real since α times the largest
interior eigenvalue is below four. Thus |hₜ| ≤ t for
the calibrated gain. The code adds 10⁻¹¹ at the filter
and comparison steps. These are assumed measurement
resolutions, with no machine rounding proof.

Keep all combinations n = 16, 32, 64 and W = d/n equal
to 1/2, 1 or 3/2. Each reader recovers the correct
integer in all nine preparations. The widest continuous
interval for W has width below .000014. All 54 predicted
intervals overlap the measured intervals. The smallest
gap above the infinite response exceeds .000235.
The readings on the two ends are related by reflection.
They test two sign conventions on the same experiment,
with no statistical independence assumption.

For n = 64 and W = 1 the inferred interval for W at the
first end lies inside [.9999947, 1.0000053]. The third
record gives H in [.93812512, .93812516] against a
prediction near .93812514. Substituting d = 8 uniform
records followed by d = 24 tests at n = 16 fails.
Truncating the calibration to twenty terms also fails
the length requirement.

## Which continuum is recovered?

Hold W > 0, k, s > 0 and α fixed while ε
decreases. Set

    ρ² = k₁² + k₂² + (k₁−k₂)² + s²/α
    Yε = [cosh η − H]/ε
       = (sinh η/ε) tanh(Wη/(2ε)).

Then Yε tends to ρ tanh(Wρ/2). The cosh term centres
the boundary difference. The limiting interior profile
with boundary amplitude one is
cosh(ρ(x−W/2))/cosh(ρW/2), with x the inferred
depth. It solves the normal equation u″ = ρ²u and
gives this outward derivative at both ends. In the two
horizontal coordinates and this normal coordinate the
corresponding wave equation is

    ∂ₜ² u = α [∂₁² + ∂₂² + (∂₁−∂₂)² + ∂ₓ²] u.

The horizontal form has eigenvalues one and three.
The normal term gives a third independent spatial
direction. This conclusion covers the transformed
boundary response at fixed spatial modes and positive
Laplace rates, and finite linear combinations thereof.
The two equal controls access the reflection-even
sector. The equation uses the chosen time and length
units. The test supplies no equality with the charged
packet's calibrated ruler.

For an error estimate put K = 2(cosh η−1)/ε² and

    c = [k₁⁴+k₂⁴+(k₁−k₂)⁴+s⁴ cosh(εs)/α]/12
    U = √(ρ²+ε²c),     b = ε²c/ρ.

Taylor bounds for cosine and cosh give |K−ρ²| ≤ ε²c
and |√K−ρ| ≤ b. The identity
η = 2 asinh(ε√K/2) gives |η/ε−ρ| ≤ b+ε²U³/24
by integrating 1−1/√(1+x²) ≤ x²/2. Also
sinh η/ε = √K √(1+ε²K/4), with error at most
b+ε²U³/8 from ρ. Since tanh is one-Lipschitz,

    |Yε − ρ tanh(Wρ/2)|
      ≤ b+ε²U³/8 + (ρW/2)(b+ε²U³/24).

Use the smallest admissible ρ in the denominator
and the largest admissible c and ρ elsewhere.
The largest separations of the measured and limiting
intervals are below .03174, .00799 and .00200 at the
three refinements. Each lies inside its analytic bound.
The refinement keeps the measured protocol fixed in
rescaled units. It is independent of increasing the
cosmological sphere level. The exact [memory construction](MEMORY.md)
also generates these responses on the surface.
