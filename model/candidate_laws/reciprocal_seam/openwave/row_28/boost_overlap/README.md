# Can three patches agree on a static horizon?

The answer is **no for this direct reading of the circuit records**. Two pairs of observers give candidate clock-rate ratios of 0.93764. If they are reading the same static geometry, the third pair must give at least 0.75833. It gives at most **0.72630**. The contradiction survives unknown detector gains and unknown source strengths. A larger test drops the assumptions of centred sources and a shared rest frame. It also distinguishes the measured responses from a common family of static boosts.

These are commissioned measurements of the fully enrolled Level 4 face field. A positive control predicts 160 other responses on exactly these patches. The test addresses one way of identifying a physical horizon. The [static area proof](../static_cap/README.md) permits other ways.

[Plan](DESIGN.md) · [Measured intervals and routes](readings.json) · [Inferences](result.json) · [Finite proof](Boost.lean) · [Controls](test_boost.py)

## A metric from two reciprocal readings

Let a group read the change in the expectation of its reference modular generator, K = −log σ, on launching a pulse inside its patch. Write Mᵢⱼ for this change in nats when group i reads pulse j. Assume the modular generator acts on the perturbation as a constant times the static boost charge of that observer. This is a **physical hypothesis**. The [cosmology paper](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L216-L243) distinguishes such a reading from elapsed time. A sequence of commuting journal labels alone supplies no modular rotation. An invertible linear flow on a finite-dimensional invariant subspace cannot generate a strict half-sided inclusion there either. [Finite theorem](../../../../../../Lean/QFT/FiniteModularInclusion.lean)

First take observers momentarily at rest on a common time-symmetric section of a de Sitter region. In radius units represent the section by unit vectors x in four Euclidean dimensions. An observer at nᵢ has home boost in the plane of the common time direction and nᵢ. On this section the boost gives a purely temporal vector of magnitude nᵢ·x. This follows by differentiating the boost of (0,x) at zero rapidity. For points inside the observer's static patch, nᵢ·x is positive. It is the instantaneous lapse of the static time there relative to the centre. A clock comparison at fixed radius requires a supported beacon.

If the energy first moment of pulse j points along nⱼ, its response therefore takes the form

    Mᵢⱼ = aᵢ bⱼ qᵢⱼ,       qᵢⱼ = nᵢ·nⱼ,
    qᵢⱼ² = Mᵢⱼ Mⱼᵢ / (Mᵢᵢ Mⱼⱼ).

The positive factors aᵢ and bⱼ allow a different reading gain per observer and strength per pulse. A point perturbation at the centre suffices. An extended pulse can qualify by its first moment. For any positive table one may recover these candidate ratios. Compatibility also requires the gain ratios Mᵢⱼ/Mⱼᵢ to multiply to one around every cycle and the matrix q to be positive semidefinite of rank at most four, with unit diagonal. These tests suffice for the stated factorization. Take a Gram decomposition for the directions, choose positive tᵢ with tᵢ/tⱼ = Mᵢⱼ/Mⱼᵢ using the cycle checks, and put aᵢ = √(Mᵢᵢ tᵢ), bᵢ = Mᵢᵢ/aᵢ.

This would yield a prediction with an independent test. A supported beacon at j should report proper clock ratio qᵢⱼ to observer i. For an independently surveyed proper sphere of area S through j about i, the predicted horizon area is S/(1−qᵢⱼ²) for qᵢⱼ < 1. Compare this with the calibrated area of Level 202. The [same-horizon implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean) then gives Λ = 12π(1−qᵢⱼ²)/S on the stated branch. Interpreting a modular ratio as a lapse, measuring the area and transferring the comparison to the physical observer are all substantive premises.

**Three observers suffice to check consistency.** Let A, B and C pool the groups centred on faces 1, 425 and 289. Each contains all three pulses and their full one-ring neighbourhoods. They find q_AB and q_BC in [0.93764060, 0.93764095]. For any nonnegative a below both true adjacent ratios, expanding |n_A+n_C−2a n_B|² ≥ 0 gives q_AC ≥ 2a²−1. The [rational calculation](infer.py) uses the unrounded squared ratios. It requires q_AC ≥ 0.75833979 and obtains [0.72629872, 0.72629899]. Even widening **every** modular entry independently by 0.04 nat gives a required minimum of 0.73710033 and an upper reading of 0.73138950. At 0.05 the test becomes inconclusive. Any one of these pairs can have its own geometry. The discrepancy appears when the three comparisons must agree.

## Would angular averaging fix the problem?

A separate [check after the three-group result](monopole.py) retains only two averages. Call the pole 0 and the five neighbours i. Average the five positive q₀ᵢ to obtain r. Average qᵢⱼ over all 25 ordered neighbour pairs, including five unit self-readings, to obtain s. This assumes the same alignment of the pole pulse's energy moment with its own centre as for the five other pulses. Different loop costs and detector gains cancel before averaging. The method needs no equal angles, equal strengths or fitted radius.

The mean of the five unit vectors would have squared length s and projection r onto the pole. Hence s ≥ r². The [measured means](monopole.json) give **s ≤ 0.865576 and r² ≥ 0.917447**. Even allowing another 0.1 nat of error on every individual modular response leaves s ≤ 0.876429 against a required 0.887656 or higher. The interval test is inconclusive at 0.25 nat. A control uses the pole e₀ and five directions 0.8 e₀ + 0.6 u, with u equal to ±e₁, ±e₂ or e₃. Their responses rescaled by unequal row and column gains return r = 0.8 and s = 0.6544 and pass this inequality. Thus losing fine angular information after normalizing these responses does not reconcile the remaining two means. A different physical coarse graining before the modular measurement would need its own comparison.

Run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.boost_overlap.monopole` from the repository root and compare the output with [monopole.json](monopole.json).

## Removing the point and rest assumptions

Consider a compact source perturbation j enclosed in every region on one common comparison surface. Suppose each modular response is the associated charge of a vector field ξᵢ, up to the gain of the reader. In the stress description this means

    Mᵢⱼ = aᵢ ∫ ξᵢᵃ ΔT⁽ʲ⁾ₐᵦ dΣᵇ.

The perturbation can be extended, signed, anisotropic or time dependent. What matters is the **same** stress difference on the common region, with no extra source-dependent boundary term outside it. The integral merely describes a linear functional of ξᵢ. Any such functional per pulse is allowed, including an unknown one. If the fields span at most r coordinates, Mᵢⱼ = Σₖ uᵢₖ vⱼₖ and the matrix has rank at most r. This gives a finite forecast. Once r rows and r columns form an invertible block B, the remaining corner for adjacent column c and row w must equal w B⁻¹ c.

* **Four coordinates for static observers at common rest.** The spatial first moment of each source is an arbitrary four-vector. It need not point at any reader.
* **Five for balls in a common flat rest frame.** A lapse proportional to ℓ²−|x−x₀|² uses the constant, three coordinates and |x|². This tests an exact version of the [small-ball input](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4010-L4031). The paper allows errors from finite collars, locality and transport.
* **Ten for arbitrary de Sitter static generators.** A boost preserving a static patch acts on ambient coordinates Y as ξ = GY with G antisymmetric after lowering its first index in signature (−++++). There are at most ten independent entries. Different planes, clock gains and observer velocities are allowed. No common rest assumption is needed.
* **Fifteen even for arbitrary conformal generators in one conformally flat 3+1 chart.** In a connected flat representative, write ∂ₐξᵦ+∂ᵦξₐ=2φ ηₐᵦ. Differentiating and permuting indices gives $\partial_a\partial_b\xi_c = \eta_{bc}\partial_a\phi + \eta_{ac}\partial_b\phi - \eta_{ab}\partial_c\phi$. Taking the divergence in c gives 2∂ₐ∂ᵦφ = −ηₐᵦ □φ. Tracing gives □φ=0 and thus the Hessian of φ vanishes. At one point four components of ξ, six antisymmetric first derivatives, φ and its four first derivatives determine the field. A conformal change of metric preserves that space of vector fields. This case still requires a linear response on the shared support.

The predictions below withhold the lower right entry of each square. They are retrospective consistency checks, with the measurements reused across tests. The last column gives additional independent error per entry that still leaves the entire square incompatible. It is a sufficient margin in nats. The prediction intervals themselves include the acquisition errors alone.

| Geometry under test | Groups × pulses | Predicted corner | Corner from the simulated field | Additional margin |
|---|---:|---:|---:|---:|
| Common rest, neighbour groups | 5 × 5 | 16.42468–16.42473 | 13.60484–13.60485 | 0.13509 |
| Flat tangent balls, all six groups | 6 × 6 | 16.01617–16.01623 | 13.60484–13.60485 | 0.05510 |
| Static boosts, adding unions | 11 × 11 | 21.32365–21.32420 | 20.69943–20.69947 | 0.00657 |
| Conformal generators, adding intersections | 16 × 16 | 20.48523–20.56285 | 18.52019–18.52020 | 0.00041 |

The union and intersection groups are independent candidate readers. No theorem asserts that such a group has a geometric modular generator. The last two tests address the proposal that **all** the listed groups read such generators. A different selection of physically admissible patches, a different region for the same source, larger physical errors or additional nonlocal terms can change the conclusion.

## Which records went into the comparison?

The [acquisition](acquire.py) repeats the [signed return protocol](../../experiments/loop_caps/README.md#reconstruct-the-modular-generator) on the complete Level 4 wiring of release `20261203-electric-seams-v1`, seed 2026120113. The run index SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The [archive](../../../runs/manifest.json) supplies the wiring. The comparison commissions **full enrollment**, the [declared face field, action unit 18 and Gaussian reference](../../../SPEC.md#declared-construction), and matched displaced preparations. It makes no extrapolation to ordinary enrollment or Level 202.

1. Owner 0 has a lower single. Owners 5117–5119 have balancing colours. The others hold upper singles. A fixed balanced electric reference may be subtracted. Full exchanges take the lower to the rim, wind one or two circuits and undo the access path. The [route replay](routes.py) checks both signs and both relative orientations, each link increment, and exact restoration of the stocks. There is no free field step during a write. A winding of face f gives 3 C e_f for oriented seam incidence C, with zero added magnetic flux. For a single ordinary loop the blank-subtracted conserved work in action units is 3/2 after sign averaging. Two neighbouring equally oriented ordinary loops cost 5/2 because their common link cancels.
2. The six individual sources are faces 0, 1, 425, 289, 153 and 2 in order. Five further programs wind the pole and each neighbour. The last five wind consecutive neighbours including the wraparound. Every reader pools seam differences and fluxes of its listed faces. Six groups use faces through three contacts from a source face. The next five use the unions of the pole group with each neighbour group. The final five use the corresponding intersections. The groups have 31, 34, 38 and 27 faces respectively. Membership and circuit owners are in [the receipt](readings.json). The contact count defines a roster only.
3. The ordinary field calibration uses signed seam returns through 1,900 face steps after each of 51 launches, on separate copies. The [two covariance blocks](returns.json) reproduce the earlier digest `d237218344192843d211d71486eb4328d77cc662d17fd7e4323a41adec6c7d45`. The [filter proof](../../experiments/loop_caps/pulses.py) bounds each covariance entry error by 10⁻²¹. These are computed mean readings under a supplied probe and reference. Their arithmetic resolution is no estimate of the precision available to a laboratory.
4. Use the potential-centred variables q−Φ/(6A), Φ, with area A, and condition on the total flux of the group. For the restricted covariance blocks X, P and difference matrix J against face 0, the modular quadratic form is the integral of [JXJᵀ−u²JP⁻¹Jᵀ/4]⁻¹ from 0 to 1. A signed winding word b gives the value of the form on Jb divided by four. This factor is 3²/(2 × 18). A displacement changes no covariance or central distribution. Its relative entropy equals the change in modular expectation. Read each labelled sign separately before averaging. The [integer enclosure](../../experiments/loop_caps/charge.py) validates the diagonalization, including nearly pure modes. The [reader](measure.py) verifies the cyclic permutation directly on both integer blocks before using it to carry the bounds to the other spokes. Its stored endpoints are integer multiples of 10⁻¹¹ nat.
5. The parallelogram identity predicts M(b−c) = 2M(b)+2M(c)−M(b+c) for each pulse pair on each region. All **160** opposite-winding intervals intersect their predictions. The widest prediction spans 0.00013723 nat. Moving any target up by 0.001 fails. This tests the common quadratic readout. The controls reuse its covariance calibration.

## Numerical bounds and replay

At interval centres T of an n by n square, the [checker](infer.py) verifies D T = I by exact fractions. Let δ be the largest half-width. Any further entry allowance η with n(δ+η) ‖D‖∞ < 1 leaves the matrix invertible, since multiplying a null vector by D would strictly reduce its largest component. The norm is maximum absolute row sum. [Lean](Boost.lean) checks the dependency, the inverse contradiction at any dimension, and the two scalar lapse identities. The geometry, calibration and measured intervals enter as hypotheses.

For the forecast, use δ from only the other entries, m = n−1, x = B⁻¹ c and y = w B⁻¹. The perturbed solution x′ obeys

    ‖x′−x‖∞ ≤ ‖B⁻¹‖∞ δ (1+‖x‖₁) / (1−mδ ‖B⁻¹‖∞) = e.

Indeed B(x′−x) is the change of c less the change of B applied to x′. Hence ‖x′‖₁ ≤ L = ‖x‖₁+me. Applying y to that same residual and adding the change of w gives an error at most δ[L+‖y‖₁(1+L)] on the forecast. The held value enters only the final comparison and the separate full-square margin.

Run from the research checkout with the project Python and Lean dependencies. The last command repeats the full 51-launch calibration. The other commands use the sealed blocks directly.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam.openwave.row_28.boost_overlap
d=model/candidate_laws/reciprocal_seam/openwave/row_28/boost_overlap
python3 -B -m "$m.infer" | diff - "$d/result.json"
python3 -B -m unittest "$m.test_boost"
python3 -B -m "$m.measure" | diff - "$d/readings.json"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Boost.lean")
python3 -B -m "$m.acquire" | diff - "$d/returns.json"
~~~
