# When does one beam fix the response to every radiation direction?

**A common pointwise response and conservation suffice to reduce the problem to a single coefficient.** Thirty changes to the source test the directions needed for the argument. They leave the coefficient undetermined, including whether it is zero. One independently established equilibrium comparison could fix it. A separate trace test is needed for matter at rest.

[Short proof and experimental order](short_proof.md) · [Finite algebra in Lean](BeamResponse.lean) · [Receipts](beam_response.json) · [Preparation](beam_response.py) · [Independent matrix check](test_beam_response.py)

## 2b · The implication

At a common event choose matched orthonormal frames in a smooth four-dimensional de Sitter vacuum. Let T be the first change of independently measured material stress after common vacuum subtraction, and E the first change of G+Λg inferred from the shared geometry. Raise both indices in the reference frame. The contracted Bianchi identity gives ∇·E=0 because the background G+Λg vanishes and Λ is fixed.

**Physical hypothesis to test.** In a neighbourhood let E(x)=Mₓ[T(x)] with the same differentiable linear map for every allowed perturbation. At this order only the value of the stress at the event may enter. This is a substantive assumption about which observations determine the response. It excludes separate dependence on gradients, history, another source or independent degrees of freedom in E. It permits an arbitrary map between symmetric tensors, including anisotropy, and permits M=0. No isotropy or gravitational action is used below.

1. Choose a null direction k=(1,n), |n|=1. Prepare three stress variations vanishing at the event, with derivatives a⊗k⊗k for three independent covectors a annihilating k. Conservation of the source holds there. Since T=0, the derivative of M drops out of ∇·E. Thus a annihilates each column of M(kkᵀ). All columns must be parallel to k. Symmetry forces **M(kkᵀ)=κₖ kkᵀ**.
2. Take the six signed Cartesian axes and (3,4,0), (3,0,4), (0,3,4) divided by five. These nine dyads form a basis for symmetric tensors of zero Lorentz trace. A tenth direction (−2,2,1)/3 has dyad coordinates

       (5/9, 7/18, 1, −7/54, 2/9, −1/9, −25/27, −25/54, 25/54).

   Applying M to this expansion forces all nine gains to equal the tenth because every coordinate is nonzero. **Ten directions are minimal for this eigenvector test.** Nine independent dyads permit nine distinct gains. A set failing to span leaves a free complement.
3. Consequently **E=κ T on the trace-free subspace**. The independent rational check imposes the divergence constraints on all 100 entries of M. It finds rank 81 before the last direction and 89 afterwards. The eleven free parameters are one overall coefficient and a symmetric tensor D multiplying tr T. For the extension repeat the tests throughout a region. Conservation on ordinary nonzero, conserved beams then gives k·∂κ=0. Four spanning directions give a constant κ on a connected region.
4. For general stresses M[T]=κT+D tr T. At T=0, four independent gradients of tr T force D=0 by the same divergence argument. With an independently established Lorentz-equivariant map D is proportional to the metric and one nonzero trace gradient suffices. The [four trace controls](trace_gradients.md) identify a restriction here. The conformal scalar beams all have zero trace. A rest source has a nonzero trace and requires that extra inference.

**One normalization.** If the same κ holds over the reference ball, the [geometric identity](cap_curvature.md) gives δArea at fixed proper volume equal to −κ times the weighted stress integral. For the [ordinary beam](null_beam.md) that integral is nonzero and the corresponding entropy slope is 2π times the integral. An independent stationarity result therefore fixes **κ=2π/η** with c=ℏ=1. Measuring η from this equality or assuming Einstein dynamics to obtain the area change would be circular.

## 2a · Can the prepared guides supply the required derivatives?

Use the [same holders and gains](null_beam.md#2a--three-profiles-from-observer-comparisons) at Level 202 group 4077605815. C compares displaced field readings and D checks their covariance at different centres. The guide holders record the signs on separate copies. Supplies include independent angular paths, a common clock and pulse calibration, linear combination of responses and the scalar field interpretation. The calculation below checks the source preparations. To identify E one would instead need the [moving observers' volume or optical comparisons](tetra_probe.md) or a theorem establishing that response.

In centred flat coordinates X=(m−1/2,r) put l=T₀−n·r with T₀=m−1/2, and w=a·X with a=(−nᵢ,eᵢ), i=1,2,3. Multiply each of the three old profiles v=(l,(1−l²)/2,(1+l²)/2) by (1+w)/2 and (1−w)/2. These are local waves since dl is null and a·k=0. In the contrast use signs (+,+,−) on the first three and reversed signs on the others. Each arm draws one of its three positive-weight templates with equal probability, multiplies by √(3t) and a hidden fair sign. The signed correlation derivative is

    K(X,Y) = −(lₓ−lᵧ)²(wₓ+wᵧ)/4.

The diagonal vanishes everywhere, so the scalar improvement terms cancel. Differentiating once at each end gives w dl⊗dl at coincidence. Raising both indices in g=A⁻²η_flat and using Φ=Aψ gives A⁶w kkᵀ in those coordinates. At the centre w=0. Connections and derivatives of the gain drop out. The known common positive factor and frame conversion leave all of the linear constraints unchanged.

### A missing angular channel and the control

The original thirty drive directions all have a zero spatial component. Their cubic powers cannot produce xyz. They have exact rank 15. Adding the tenth beam direction raises the cubic rank to 16, the whole space of homogeneous cubic solutions of the wave equation. For each degree zero through three the calculation solves for the signed drives in rational arithmetic and checks all monomials. This extra direction is supplied to the **linear drive**. Adding it with nonzero weight to the old vacuum average alone would spoil its zero xyz moment. If positive moments through degree four are needed, mix the old rule equally with a new one assigning 13/40 to the six axes and 27/40 to the 24 signed permutations of the new direction, uniformly within each set. The checks verify the second and fourth moments. The angular limit requires separate evidence.

Use the imaginary contact sign difference with interval h=1/N. Its centred difference on u⁴/4−h²u²/2 is u³. Four adjacent sweep readings interpolate a cubic. For each centre compare the two ends X±εu, ε=1/32, using the four coordinate directions and their six pairwise sums. Dividing the covariance by −2ε² gives w(dl·u)². A centred difference in the four centre coordinates then recovers each derivative. All samples stay on the original pulse plateau.

Across ten directions and three gradients at N=512 and 1024 the largest absolute derivative error is below 6×10⁻¹³ on a unit maximum. Freezing the guide turn returns zero and incurs unit error. These are deterministic simulated sign responses. The rational rank calculation concerns the ideal profiles. A physical conclusion needs observation errors, matching of the source and the response map on those same preparations and a bound on contributions beyond that map.

### How this could fail

Even universal conservation cannot establish the pointwise hypothesis. In flat space the addition (g□−∂∂)tr T is identically conserved, vanishes on all the radiation tests and need not vanish on matter. On a de Sitter reference, adding Λg tr T to that expression cancels the Ricci commutator. Compare sources with the same local stress and different trace curvature, or different prior histories. Also, an unresponsive geometry M=0 passes every homogeneous constraint above. One nonzero independently normalized comparison is essential.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.beam_response` from the repository root.
