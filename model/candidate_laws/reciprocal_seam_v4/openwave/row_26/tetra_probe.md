# Five readings isolate the rest projection

**One rest frame and four moving frames suffice to extract the local Einstein response along the rest observer's time axis.** This works for an unrestricted symmetric Ricci perturbation. In the measurement class below four readings cannot suffice. Five more settings recover the full tensor. The signed scalar guides test the source side of this comparison. None of their signs is an observed four-volume.

[Readings](tetra_probe.json) · [Replay](tetra_probe.py) · [Exact identities and checks](test_tetra_probe.py) · [Scalar preparation](null_beam.md) · [Optical comparison](../row_27/beam_optics.md)

## 2b · A short test for a common metric

Use one event and matched local orthonormal frames in signature (−+++). Each geodesic observer compares calibrated four-volumes between tips on its own clock at ±τ/2 about that event. Denote by δ the same signed preparation slope on all devices. The [short-diamond result](diamond_frames.md) gives

    c(u) = lim 4 δ log[Vᵤ(τ)/(16 Vᵤ(τ/2))]/(3τ²) = H(u,u),
    H = δ(Scal g + 6 Ric)/180,       δG = 30 H − 12 tr(H) g.

Use the **four** sign triples w=(±1,±1,±1) whose entries multiply to +1. They sum to zero and Σ w wᵀ=4I. The four observers have unit velocities (2,w), so ordinary speed √3/2. Let c₀ be the rest reading. All mixed terms cancel from the sum, giving

    δG₀₀ = 18 H₀₀ + 12 Σᵢ Hᵢᵢ = 3 Σw c(2,w) − 30 c₀.

Absolute error ε in each limiting coefficient costs at most 42ε. The duration, clock drift, density and truncation limits of the [volume calibration](diamond_frames.md) apply. With the common metric equation and an independently fixed κ, this compares directly to κ δT₀₀. No beam alignment or radiation equation of state enters the inversion.

**Optical alternative.** Use the same rest reading and four vertex pencils with normalized null directions k=(1,w/√3). For L=δ log(screen area / solid angle), affine length l and a de Sitter reference,

    q(k) = lim −8 [L(l)−L(l/2)] / l² = δRic(k,k) = 30 H(k,k),
    δG₀₀ = (3/10) Σw q(k) − 18 c₀.

Here the Ricci contraction is in the matched tetrad. The first equality follows by integrating the [linear optical focusing law](../row_27/beam_optics.md) for smooth curvature. The total error is bounded by 1.2 εq + 18 εc. A pure metric addition to H changes c₀ and evades every null probe. Even infinitely many measured pencils would miss it.

**Why five are necessary.** Take a fixed set of single-direction linear contractions of H along causal vectors. An unrestricted tensor can give identical readings for every shift in the kernel. Recovery requires the selector diag(18,12,12,12) to lie in the span of the measured outer products. Its ordinary matrix rank is four. With exactly four independent columns a congruence with this positive definite selector forces all the coefficients positive. A positive sum of causal outer products has nonpositive Lorentz trace. The selector has trace +18. This excludes four even with mixed timelike and null directions. In the one-rest-plus-four-null case the four normalized null directions must form a regular tetrahedron. After subtracting the rest term, their weighted outer products must sum to diag(36,12,12,12) in H units. Whitening gives a square orthogonal matrix. Its column norms force equal weights and orthogonality gives pair dot products −1/3 in space. The bound does not count individual clock records, multi-output instruments or tensors constrained in advance.

## Complete the tensor and hold back one direction

Append +x, −x, +z, −z and +y. For the volume route take (5/4,3d/4) with d the signed unit axis. For optics take (1,d). The [test](test_tetra_probe.py) multiplies both exact ten by ten inverses against every independent symmetric input, including the trace. Ten scalar readings are necessary for the ten unrestricted entries. The held −y prediction is

    volume    (39/8)c₀ + (9/32) Σ tetrahedral c − Σ five axial c,
    optics    (3/2) Σ tetrahedral q − Σ five axial q.

Both residuals cost at most 12ε including the held reading, with ε the common error bound in that route. The construction complements the [nine-direction null decoder](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean) by including the scalar comparison and the five-reading rest selector.

## 2a · What was tested on the registered profiles

Use Level 202 group 4077605815. The [beam calibration](null_beam.md) identifies the two homes at port 24, the fresh X and Y guide signs at 1538…1541, the three untagged displacements, all retained trials and the timing convention. The receipt records the manifest digest. Take the same event O at m=1/2, r=0, with local flat axes from the field-0 calibration. For each flat unit observer u sample the drive at O±Ru, R=1/32, transformed to the original chart. These are finite flat profile comparisons. They do not supply the shrinking proper times in the volume limit.

The signed smooth displacement contrast at the two ends is −2R²(u⁰−uˣ)². With C₀ the common ordered vacuum comparison and δC the perturbation including the same endpoint gains, the beam test gives

    δC/(32π²R⁴ C₀) → (u⁰−uˣ)².

This equals the effective normal stress at O in units A★⁴, with A★⁴=.06969096. The four tetrahedral ratios to rest are 1,1,9,9. The code applies the volume decoder to **source projections** divided by 30 since this signed stress has zero trace. Compare the result to the expected entries T₀₀=Tₓₓ=1 and T₀ₓ=−1 in those units. The held −y target is 25/16.

| Sweeps per delay unit | Recovered T₀₀ | Predicted −y | Separate −y reading |
|---:|---:|---:|---:|
| 512 | .978840 | 1.524363 | 1.555076 |
| 1024 | .994159 | 1.551409 | 1.560657 |
| 2048 | .998651 | 1.560033 | 1.562039 |

For null directions only use the smooth driven profiles, dividing their flat contrast by −2R². The point vacuum comparison would be singular. These separate profile readings recover all entries within 10⁻⁹ at the finest setting. This is an algebra and preparation control. Numerical errors here exclude sampling and physical scale uncertainties.

**Failure control.** Average the forward and backward beams along x. Subtract the corresponding average along y, with the same grid and gain. This signed contrast has projections (uˣ)²−(uʸ)². It vanishes on all five initial settings but changes the spatial response. At 2048 the five residuals lie below 2×10⁻¹² and the held −y changes by −.562334. Agreement on the first five establishes only a rest projection, even on this limited set of preparations. The gravity step still needs independent geometric readings or a proof of the physical area and entropy premises on this same comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.tetra_probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_tetra_probe"
~~~
