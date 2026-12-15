# Can one geometry predict the gravity of the measured field?

**Yes, conditionally.** Take the measurements in our universe as the target. Use de Sitter as the local **vacuum reference** and ask what a compact pulse would change. A common four-dimensional metric with the restricted dynamics below predicts both a release and a round trip from two regional readings. The observed universe contains matter. Exact de Sitter throughout the history of observer 0 is no part of the comparison.

The new result concerns the **boundary**. When part of the scalar pulse crosses the rim, entropy and integrated stress differ. The same curvature coupling that gives the scalar equation supplies a surface contribution to generalized entropy. Including it resolves the discrepancy on [all sixteen cuts](rim_pulse.md). The geometric part still requires an independent physical premise on v4.

[Experiment plan](../GRAVITY_PLAN.md) · [Action ambiguity and one distinguishing test](coupling_choice.md) · [Independent calibration proposal](shear_gain.md) · [Clock test](boost_dial.md) · [Joint optical prediction](annular_light.md)

## 1 · Start with what C and D can compare

C counts changes in field modes over a specified clock interval. D reconstructs stress from differences of correlations, including their time and spatial derivatives, and checks the field variance on the rim. A third comparison identifies proper volume and the area of the entire boundary through surveys on the shared events. Inner and Outer compare the same light signal at departure, reflection and return. Independent releases give the inward change in the second proper-time derivative of areal radius. All intervals belong to named clocks.

On prepared v4 paths the [ordered colour signs](../row_28/guide_current.md) determine a current. With independent angular delivery and a specified gain the [field limit](../row_28/current_field.md) gives a conformal scalar action. The [compact pulses](compact_current.md) with both signs retained give a rest-frame energy ratio of two, or 1.999938 from the finite count instrument in ideal expectation. The pulses disperse. This calibration does not assign a rest mass to any catalogue defect.

## 2 · A shortcut with explicit assumptions

Set c=ℏ=1. Use the following as **inputs for reverse engineering**.

* A single Lorentzian metric with its Levi-Civita connection accounts for all the admitted clocks, light signals and freely released probes. Its vacuum has sectional curvature 1/L². Allow perturbations away from that vacuum.
* At the order tested the pure metric Euler tensor is natural, symmetric, divergence free, depends only on the metric through second derivatives and has nonzero kinetic term. Assume a single variational action with the measured matter action and a positive tensor kinetic energy. Exclude other fields in the gravitational response and higher derivative corrections at this order.
* Identify the calibrated matter action under metric variation, including its curvature coupling. This is stronger than knowing the field equation on a single vacuum. Use common units, a regular centre, a common vacuum subtraction and a vacuum exterior during the probe. Any geometric contribution from vacuum polarization must already be accounted for at the stated order.

In four dimensions [Lovelock's theorem, Theorem 2.6](https://arxiv.org/pdf/1005.2386#page=9) restricts the pure metric tensor to a constant combination of G and g. The vacuum fixes the ratio. Up to terms invisible to the bulk equation, a representative action on this branch is

    I = ∫ √|g| [(Scal−6/L²)/(2κ) − (∇Φ)²/2 − Scal Φ²/12] d⁴x,
    G + (3/L²)g = κ T,     T = −2 δI_matter / (√|g| δg⁻¹).

The prepared field establishes the scalar equation on the chosen geometry. The displayed action extends it to metric variations. That extension still needs the [source test](coupling_choice.md). The geometric hypotheses determine the **form**, leaving κ free. The single action is what ties the material response to the kinetic coefficient of metric disturbances. Locality, universal coupling and the identification with observer geometry have to be established on the candidate. A fixed de Sitter background supporting the same waves is an immediate counterexample if the metric is held external.

## 3 · Account for the whole boundary

Put L=1 for the rest of the calculation. At reference radius 0<a<1 write q(x)=√(1−x²), f=(q(x)−q(a))/a. Use the time-symmetric round rest section, unit normal n and fixed **proper** volume. Define

    T_f = ∫ f δTₙₙ dV,    U = δ⟨Φ²⟩,    B = ∮ U dArea.

Use matched vacuum-subtracted quantities on the reference cap. The [scalar comparison](current_ball.md#two-independent-routes-to-the-derivative) gives the untagged regional entropy slope Y=2π(T_f+B/6). The flat improvement term follows by integration by parts. The conserved conformal flux transports T_f to the round slice and Φ² times the area element is invariant under this conformal change. The [local generator](https://arxiv.org/abs/2012.00565) and the [scalar boundary convention](https://arxiv.org/abs/1610.02261) matter. The signed difference of the original preparations had U=0 and could not test this term.

For a term F Scal in the action the [Wald prescription](https://arxiv.org/abs/gr-qc/9307038) gives the surface density 4πF. Use that local prescription on the entangling surface, with no other varying edge or centre term. In particular the [nonminimal scalar contact term, Eq. 4](https://arxiv.org/pdf/1506.05792#page=4) is −2πξ⟨Φ²⟩ for ξ=1/6. This requires identifying the regional register and its subtraction with that prescription. Absorb a constant vacuum contribution in the area coefficient η. Then

    δS_surface = η δArea|V − 2πB/6,       η = 2π/κ,
    Y + δS_surface = 2π T_f + η δArea|V.

At m₀=.504 and a=1/128 the wide pulse gives .100293−.079522 ≈ .020772. The narrow pulse gives .306411−.133906 ≈ .172505. D's independent stress integral agrees in both cases. The maximum discrepancy across both pulses, two epochs and four apertures is below 10⁻¹³ in numerical quadrature. This is a check of the limiting formula. It gives no experimental uncertainty for a finite set of clocks.

The purely [geometric cap identity](cap_curvature.md) gives −δArea|V=∫ f δ(G+3g)ₙₙ dV, using the varying unit normal, equivalently the variation of the vacuum-subtracted tensor at the reference normal. Consequently there are two valid directions of inference.

1. **Given the common action**, the response equation implies stationarity for the prepared variations above. That is a consistency check of the boundary prescription.
2. **Given independent fixed-volume stationarity**, the same identity forces the weighted curvature response. On common regions with the required directional coverage and errors the [OPH implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L284-L302) then gives the local response. The [finite stationarity lemmas](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) require the stated coverage or an attained ceiling along an admissible path.

Using the first direction to supply the premise of the second would be circular. The [two-sided test](coupling_choice.md) singles out one curvature coupling within a stated family. It still needs the physical geometry. [Entanglement equilibrium](https://arxiv.org/abs/1505.04753) and [de Sitter diamond thermodynamics](https://arxiv.org/abs/1812.01596) motivate this approach. A [holographic first-law argument](https://arxiv.org/abs/1312.7856) likewise requires a particular entropy map. The [causal order](../row_27/count_echo.md) alone fixes neither the proper volume nor the surface term.

## 4 · The same source predicts the release and the light signal

For caps enclosing the pulses the rim term vanishes. With Xₐ=aYₐ/(2π), the combination

    E=[q(u)Xᵥ−q(v)Xᵤ]/[q(u)−q(v)],       u=1/4, v=3/8

gives 14.20217 and 28.40433 on the central static clock. It predicts Y at 1/2 before using that interval. In the [empty annulus](compact_current.md#2b--testing-the-same-pulse-with-a-curved-ruler) the spherical constraint gives F=(dr/dℓ)²=1−r²−2tμ/r with μ=κE/(8π) per unit drive t, and the vacuum lapse is proportional to √F. The sign convention uses increasing proper radius ℓ. Equivalently the area comparison first gives the annular mean E/(4η), with independent [vacuum equations](../row_27/exterior.md) fixing the radial constancy and lapse.

* **OW-26.** At release, to first order, d²r/dτ²=r−tμ/r². After subtracting the vacuum contribution the inward change is four times as large at 1/4 as at 1/2. The narrower pulse doubles it. This compares independently surveyed radii and freely moving probes.
* **OW-27.** At the separate optical endpoints .28 and .40 the [fixed-endpoint prediction](annular_light.md) gives smaller emission and arrival angles and a longer proper round trip. The logarithmic change in the ratio of the two angle sines divided by the change of return duration is 1.318048. A lapse tilt preserving all spatial surveys gives 1.531477. The comparison removes the source amplitude and κ, provided the change is resolved.

## 5 · What would turn this into a v4 result?

**G1 and G4** require a proper survey of these same records and a physical edge and area assignment. The [best common gap change](modular_dial.md) fails the [moving-clock comparison](boost_dial.md), its [local sign test](local_limit.md) and the [exterior coverage test](compact_dial.md). **G2 and G3** have a controlled material comparison for the prepared free scalar. Identifying that stress with the physical metric variation still requires the coupling test. **G5 and G6** require coverage, controlled errors and one independently normalized gravitational response across sources.

The [strain comparison](shear_gain.md) could fix κ independently of a force under the joint-action assumptions. The [screen census](../row_28/census.md) alone gives a normalization only if its entropy is the geometric area term with a fixed zero. A [topological term](https://arxiv.org/abs/0705.1518) can shift horizon entropy at fixed topology without changing the local equations. Prefer an independently calibrated entropy **difference** over proper area at fixed topology. Inserting a Planck area to infer Newton's constant imports that calibration.

The testable shortcut is to compare the same coefficient in ordinary matter, the geometric response and the surface prescription. No metric response, unfitted strength, galaxy source or physical horizon identification has been extracted from the law here. OW-19 and OW-26 through OW-28 remain open.
