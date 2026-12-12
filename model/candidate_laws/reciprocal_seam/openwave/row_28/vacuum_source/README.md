# A closed surface can fix the vacuum term without identifying a horizon

A [mixed response to two opposite light directions](opposed/README.md) can test the required curvature at one section. The complete Level 2 field reader is insensitive to both commands.

On a specified vacuum branch, [three total areas](front/README.md) of one advancing light front can replace local beam area measurements. The [Level 202 arrival groups](../light_area/collective/README.md) fail the proposed whole-screen identification on the expanding branch.

A network of observers surveys the area of one closed surface with
the topology of a sphere. At each station they compare how neighbouring
ranges change in two normal directions and how three light beams spread.
On the four-dimensional Einstein branch, **one signed sum of these
readings determines Λ**. No static chart, central clock, spherical
symmetry or future reception boundary enters the result.

[Three narrow light bundles](pencils/README.md) give a sufficient comparison in vacuum using just ordered area readings at each station.

The Reciprocal Seam records establish the carrier topology on three
complete small spheres and supply a candidate three-direction
calibration at 14 Level 202 stations. The physical survey, shape and
light responses remain open. A comparison with the same area and zero
shape response can give one third of the proposed vacuum term.

[Design](DESIGN.md) · [Algebra checked in Lean](Source.lean) ·
[Readings and controls](readings.json) · [Replay](measure.py) · [Tests](test_source.py)

## Which constant needs a measurement?

The [conditional action](../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L545-L555)
leaves the additive vacuum energy free. A common phase on a sector is
invisible to [sector-preserving comparisons](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean#L337-L413).
The [finite Einstein composition](../../../../../../Lean/Geometry/SourceOrderEinsteinComposition.lean#L225-L250)
requires a normalization in a timelike component. The
[small-ball reconstruction](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175-L251)
and [cosmology paper](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L125-L157)
explain how conservation keeps a shared vacuum term constant.
Here we seek its value from records under the independently established
equation G + Λg = κT on the same connected domain. We take κ = 8πG_N
in units c = 1 and a fixed [stress reference](../volume_readout/VACUUM.md).
The vacuum case sets the material T relative to that reference to zero.

## What the observers can compare

Assume a smooth spacelike two-sphere Σ of proper area A reconstructed
from calibrated, mutually comparable records. Choose at each event
a local orthonormal frame with station velocity e₀, tangent axes
e₁,e₂ and spatial normal n = e₃. The metric signature is −+++.
Choose three unit tangent directions v spaced by 120°. Relabelling
them or rotating their common zero has no effect.

* For each normal e₀ and n, survey infinitesimal fractional changes in
  neighbouring proper lengths along v, per unit normal displacement.
  The time displacement uses the station's own proper clock. Use normal
  flow with no tangential drift. These rates are vᵀBv for the two
  symmetric shape matrices B₀ and B₃. For three rates b₁,b₂,b₃ the
  determinant is [(Σ bᵢ)² − 2Σ bᵢ²]/3. Write δ = det B₃ − det B₀.
  Reversing a normal leaves its determinant unchanged.
* Launch a narrow pencil of light initially tangent to Σ along each v.
  Normalize its affine parameter by unit frequency at launch, so
  k = e₀+v. Read the negative relative second derivative of transverse
  separation in the common direction n on a parallel screen, with
  initial separation along n. The Jacobi equation gives N(v) =
  R(k,n,k,n), taking positive focusing as positive N. Let M be the
  average of the three N readings. These are curvature readings of
  free rays. Light constrained to stay on the surface needs a separate
  calibration.
* If material is present, measure S = κ(2ρ+T₁₁+T₂₂−T₃₃) in that same
  frame. Include all apparatus stress and any flux through the surface
  in the source account. This expression uses the diagonal stresses.

With all integrals taken over the same proper area,

    Λ A = 12π + ∫Σ (2M − 3δ − S) dA.

This gives the Level 202 number exactly if A is the independently
calibrated 20·4²⁰² P★ ℓP² and the signed integral vanishes. It is
enough for the integral to vanish. No pointwise zero or extrapolation
to a horizon is necessary. A nonzero integral at that calibration
falsifies this normalization. If the combined integral has error ε
and A is known exactly, the absolute error in Λ is at most ε/A.
For a positive numerator interval and uncertain positive area divide
its lower endpoint by the upper area bound and conversely. The
[usual conditional prediction](../fixed_capacity/README.md) is
1.0708228 × 10⁻⁵² m⁻². On an Einstein vacuum the sum of the three
orthogonal relative free-fall accelerations per unit separation
is c²Λ. Isotropy is needed for each arm to read c²Λ/3.

## Derivation

Put X = R₁₂₁₂, P = R₁₃₁₃, Q = R₂₃₂₃ and Z = R₀₃₀₃ in the curvature
convention where unit positive constant curvature has X=P=Q=1
and Z=−1. The three directions have mean zero and second moment
I/2 on the tangent plane. Consequently

    M = Z + (P+Q)/2,
    G₀₀ = X+P+Q = Λ + κρ,
    Ric₃₃ = P+Q−Z = Λ + κ(ρ−T₁₁−T₂₂+T₃₃)/2.

The first equality keeps all mixed terms before averaging. Two
directions with positive weights and zero mean must be antiparallel,
so cannot have full-rank second moment. Three are minimal for this
unbiased average over arbitrary curvature tensors. For the shape
determinant, apply the same three directions to a symmetric matrix
with rows (a,c) and (c,d). The readings are a and
(a+3d±2√3 c)/4. Substitution recovers ad−c².

The Gauss equation gives intrinsic Gaussian curvature K = X+δ.
Combining the previous lines yields

    Λ + S = 3 G₀₀ − 2 Ric₃₃ = 3K − 3δ + 2M.

For a smooth geodesic triangulation the integral of K on each triangle
is its angle sum minus π. All angles surrounding a vertex total 2π.
A closed mesh has 3F = 2E, so the integrated result is
π(2V−F) = 2πχ = 4π by Gauss–Bonnet. Equivalently use the smooth theorem
directly. A surface with holes, folds or omitted curvature at singular
vertices requires its own terms.

[Lean](Source.lean) verifies both three-direction identities, the
local component elimination, the finite sum of cell integrals and the
equivalence at the target. The component interpretation, geometric
equations, topology and integrals are explicit inputs. A finite
collection of point samples needs either exact cell integration or
a controlled error estimate. No extrapolation from 14 point samples
is made here.

## Which premises were tested?

We checked the four mounted manifest hashes for release
`20261203-electric-seams-v1` against [the receipt](readings.json).
The [archived cyclic port lists](../carrier_ruler/README.md) give
2V−F = 4 on all 80, 320 and 1,280 triangle surveys. Reversing one
local rotation while retaining every neighbour changes this to zero
in each case. On the specified family a midpoint subdivision adds one
vertex per old edge and increases the face count
from F to 4F. Thus 2V−F stays fixed since 2E = 3F. This is an incidence
calculation. The same closed topology in a smooth observer survey
is a separate premise.

The [station comparison](../normal_transport/README.md) includes
observer 0, owner 1597151118, with addresses 10, 3, 1. On both port
triples recorded at the 14 stations, projections orthogonal to the
sum of the calibrated address vectors have normalized Gram matrix
3(I−11ᵀ/3)/2. This supplies the three directions **in the local
instrument**. The [prior test](../normal_transport/README.md#two-consistency-checks-on-the-tangent-interpretation)
gives reasons to avoid interpreting those directions as geodesic
bearings around the rings. Only a separately calibrated assignment
to tangent light launches and normal displacement readings could
close this step. The [loop weight](../operational_endpoint/README.md)
also needs its own physical area calibration.

## Constructed controls with area 4π

| Geometry at the unit sphere | δ | M | S | Inferred Λ |
|---|---:|---:|---:|---:|
| Flat spacetime at rest | 1 | 0 | 0 | 0 |
| Unit positive curvature, totally geodesic sphere | 0 | 0 | 0 | 3 |
| Product of unit Lorentzian and spherical surfaces | 0 | −1 | 0 | 1 |
| Spherical static vacuum with a central mass | 1/2 | −3/8 | 0 | 3/4 |
| Flat FLRW with dust | 0 | 1/2 | 2 | 2 |

In the second case take an equator of a unit three-sphere at the
time-symmetric slice of de Sitter. In the third take the sphere factor
at one event of a two-dimensional Lorentzian space of constant +1
curvature. The product has Ric = g and mixed sectional curvatures
zero. Its sphere has the same area and zero shape operators as the
equator. Only the normal light response distinguishes them here.

For the mass control use f = 1−2m/r−Λr²/3 = q² = U² in the
[static metric](../vacuum_identity/README.md). The components are
Z = f″/2 and P = Q = −f′/(2r), with δ = f/r². The mass cancels in the
inference for arbitrary m in the static region. The table uses m=1/8.
For dust take H²=1, H′=−1/2 and κρ=1 at the comparison. Then
δ = 1−H², M = −H′ and S = 2κρ. These are independent test geometries,
with no claim that the simulator supplies their optical or shape data.

## Replay from the RER root

Use Python with the repository dependencies and SymPy. Omit the
archive option for the portable calibration replay.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_source
d=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_source
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.measure" --archive "$archive" | diff - "$d/readings.json"
python3 -B -m unittest "$m.test_source"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Source.lean")
```
