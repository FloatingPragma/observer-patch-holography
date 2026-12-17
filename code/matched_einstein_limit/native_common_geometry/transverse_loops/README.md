# A regional clock query that resolves the area ambiguity

Six transverse loop-clock readings recover the missing directional curvature in the smooth completions of the native station ranges. The decoder uses integer clock counts and a radial-clock calibration, with no entropy or Einstein-equation fit. On two completions agreeing on all fifteen projected station distances and every centered rest-ball area and volume, the extra records resolve a boosted Einstein contraction difference of **32/3**. This specifies a sufficient regional query; it does not claim that native hopping clocks implement the added proper-loop instrument.

[Clock records and decoder](results.json) · [Analytic finite inversion and error bounds](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/Lean/ObserverPatchHolography/EinsteinBranch/NativeTransverseLoops.lean) · [Forward metric model and bounded replay](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/code/matched_einstein_limit/native_common_geometry/transverse_loops/measure.py)

## What the admitted native records determine

The [six-station construction](../../source_implication/full_geometry/station_balls/README.md) uses the selected faithful 80-cell source and ports (0,1,38,39,5,6). Its fifteen calibrated reciprocal separations can be realized by smooth chamber-and-tube metrics. The raw directed detection-time means have a separate scalar-clock fitting residual; the geometric interpolation concerns the explicitly projected lengths. No exact stationary optical interpretation of those raw stochastic times is inferred here.

Inside a station chamber take a round normal metric of radius a and add

    hB = hround + (x×dx)ᵀB(x×dx),
    B± = diag(b±σ,b∓σ,b),   b>|σ|.

The tensor increases lengths and vanishes on radial tangents, preserving every existing minimizing station path. A quarter turn interchanges the two local completions, so their centered proper-ball volumes and areas agree at every sufficiently small radius. They have different curvature along the same tagged axis. The [independent moving-ball integrals](../../source_implication/full_geometry/station_balls/timelike_areas/README.md) give different fixed-volume areas in a moving frame.

Any decoder of those common geometric records must return the same estimate on the two completions. The worst curvature error is at least half their separation. With the registered axial observer u=(5/3,4/3,0,0), the separation is 32/3 and that error floor is 16/3. `same_record_error_floor` checks this finite inference. Additional transverse-sensitive information or a proved selection law is needed to distinguish the completions. The following query is one sufficient choice, not an additional requirement on every OPH construction.

## The extra regional observation

Choose a tagged orthonormal tangent frame and an independently ranged proper radius r. Enroll a circular guide by exponential radial rays in a plane with unit normal n. A local observer sends a null signal around that guide and records its return on its own clock. In the supplied ultrastatic completion, elapsed proper clock time is the guide's proper length. Ideal guides, reflections, tangent directions and clocks are part of this proposed instrument. Their relation to the actual native preparation is not assumed.

Let S(r)=a sin(r/a). For the circle x=r(cosθ e+sinθ f), its tangent satisfies x×dx=r²n dθ. Direct contraction of the metric gives

    Ln(r)² = 4π²[S(r)² + r⁴ nᵀBn].

Two orthogonal normals therefore give (Le1²−Le2²)/(8π²r⁴)=σ exactly in this family. The isotropic term cancels before taking a limit. This is a clock comparison sensitive to the missing anisotropy, rather than a source statistic renamed curvature.

For all six components, use one normal on each antipodal axis of an icosahedron. Define Pi=ni niᵀ and

    qi(r) = [Li²/(4π²)−r²]/r⁴,
    Ĉ = (5/4) Σi qi Pi − (I/4) Σi qi.

The six axes satisfy ΣPi=2I and their quadratic Gram has off-diagonal entries 1/5. Thus the displayed inverse reconstructs the quadratic tensor. Since

    qi = niᵀ[B−I/(3a²)]ni + O(r²),

one obtains spatial Ricci from R̂=3(Ĉ−tr(Ĉ)I). In the ultrastatic completion G00=−3tr(C) and G(u,u)=G00+(γ²−1)Ric(n,n). A proper-area measurement from the other observer frame is held out of this reconstruction.

## Finite clock precision and refinement

The record is an integer tick count, not the supplied metric coefficients. If a return falls in tick k, its elapsed time lies in [(k−1)δ,kδ]. The radial round-trip count similarly bounds the proper radius. The decoder uses interval midpoints and carries both widths. The forward generator evaluates the null travel integral from the metric tensor on the enrolled circle. It does not use the curvature decoder or the later area integral.

For radius interval[rlo,rhi], length uncertainty εL, radius uncertainty εr and maximum loop time M, the readout error in q is bounded by

    M εL/(2π² rlo⁴) + [M²/(π² rlo⁵)+2/rlo³] εr
      + 2 rhi²/(45a⁴).

The last term follows from the alternating cosine expansion of a²sin²(r/a) when r/a<1. The six-axis inverse bounds the Frobenius error in C by √(15/2) times the largest q error. The Ricci map amplifies that bound by at most six. `squared_loop_error` carries the finite difference uncertainties, and `area_error_from_curvature` carries a contraction error to the geometric area channel.

Choosing δ=r⁵/128 gives both clock errors O(r⁵), hence curvature error O(r²). Setting the regional radius scale ℓ=r then gives an O(ℓ⁶) error in the fixed-volume area coefficient −(4πℓ⁴/15)G(u,u), including its independent geometric remainder. This is the error order used by the existing Einstein theorem. A clock resolution held fixed as r shrinks gives no such conclusion.

| Proper scale | Loop-decoded difference in G(u,u) | Independent area-prediction error divided by ℓ⁴ |
| --- | ---: | ---: |
| 1/128 |10.666666476|0.1551144|
| 1/256 |10.666666683|0.0383903|
| 1/512 |10.666666647|0.0095736|
| 1/1024 |10.666666663|0.0023919|

The area-prediction discrepancy decreases by approximately four at each halving. The true contraction difference is 32/3. At the finest scale the independently bounded Ricci error is below 0.02782 in each completion. All clock counts, both signs and all radii are retained. These are retrospective model records on supplied smooth geometries, not a laboratory experiment or a native-gravity validation.

## Exact premise boundary

This result resolves the specific geometric ambiguity: a transverse loop query can determine the directional curvature and its area coefficient that the projected native station ranges leave undetermined. It supplies a measured-geometric estimator **if** the stated proper-loop, radial and tangent-frame instrument is established. The native program supplies no such implementation in this package. A physical clock return around an arbitrary sequence of graph ports is not automatically that proper-loop observable.

The complete spherical Einstein realization supplies its own proper-region and area receipts. It does not need this particular loop protocol, a microscopic Noether-generator identification or an absolute SI-G derivation for a held overlap test. No additional gate is imposed on that established implication.

## Reproduce

The bounded replay decodes the saved integer records and compares the independent area receipts without rerunning optical quadrature:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=code:. .venv/bin/python -m matched_einstein_limit.native_common_geometry.transverse_loops.measure
```

The explicit `--write` option regenerates the supplied-geometry clock records using high-precision optical integration. From `Lean/`, build `lake build +ObserverPatchHolography.EinsteinBranch.NativeTransverseLoops`. Four declarations compile without admissions. Source hashes bind the generator and independent area protocol beyond RER commit `d1108910a827557d95858d0decd79e579af49b34`. No prospective registration, upstream filing or row award is claimed.
