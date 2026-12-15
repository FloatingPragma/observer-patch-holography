# Can the measured changes of shape calibrate a spin-two clock signal?

**There are five independent changes after a sweep. The response depends on orientation even at equal arm length.** A 45° rotation changes the predicted variance. One natural implementation also gives zero ordered commutator at every delay. This rules out identifying these particular readings with a common multiple of an isotropic quantum strain signal.

[Shape experiment](shape_clock.md) · [Dual meter](dual_meter.md) · [Exact calculation](strain_span.py) · [Receipt](strain_span.json) · [Full colour replay](test_strain_span.py)

## 2a · Two equal arms in the record comparison

Use the [six holders](six_radii.md) 288, 291, 290, 481, 483, 480 in that order. Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Retain the parked lowers, fixed exterior and equal-charge singlets. A serves 12 and 34, B serves 01, 23 and 45. Count continuing records including waits. Use the [stationary balanced preparation](mirror_sector.md) ρ=(I+12Z)/17 where Z is the odd mirror sector of dimension one. On unprobed copies each holder reports a colour in the shared basis at the chosen stop. Keep every word. This is a simulated follow-up.

Write xᵢ for the unit indicator of the reported colour and zᵢ=(xᵢ−x₅₋ᵢ)/2. Form Hᵢⱼ=zᵢ·zⱼ and G=mean H. At G=gI, g=8/17, the log length ratio of axes 0 and 1 in the dual metric G⁻¹ has first variation −δ(G₀₀−G₁₁)/(2g). The direct metric reverses the sign. A 45° rotation gives −δ(2G₀₁)/(2g) in the dual convention. Discard the common factor and compare the five trace-free readings

    O = (H₀₀−H₁₁, H₀₀+H₁₁−2H₂₂, 2H₀₁, 2H₀₂, 2H₁₂).

These are scores of words. The linearization concerns changes of ensemble means. A word is not itself a metric.

## 1 · How many changes can a visit produce?

Let P project onto the five singlets. There are two candidate operators per score, the full diagonal word operator O and its restriction X=POP acting within the singlets. They have the same mean on every allowed preparation. With U the indicated turns, the change of the mean has operator ΔX=U†XU−X. Compute the rank of the five changes from the matrix tr(ρ ΔXᵢ ΔXⱼ). It is real here. Since ρ is strictly positive on the singlets and the changes have zero trace, this is the dimension accessible by arbitrary sufficiently small singlet preparation changes. These need not be stationary. The [tests](test_strain_span.py) also keep the components outside the singlets for the full operators.

| Time between stops | Rank | Invisible combinations |
|---|---:|---|
| A | 3 | 2z₀·(z₁+z₂) and ‖z₁+z₂‖²−2‖z₀‖² |
| B | 4 | ‖z₀+z₁‖²−2‖z₂‖² |
| A then B or B then A | 5 | None |

The invisible sums follow from the permutations at each contact. For example A leaves z₀ and z₁+z₂ fixed. A full sweep removes these nulls. A five-dimensional span is necessary for a nonzero isotropic variance in all trace-free symmetric directions. It does not establish that variance.

## 2a · A rotation and an order test

For an isotropic ensemble of transverse, trace-free tensor modes with equal orthonormal polarization weights, the angular mean projector is 2/5 times the identity on the five trace-free directions by rotation symmetry and trace. With D=(xxᵀ−yyᵀ)/2, D:D=1/2. Thus the variance of D contracted with the tensor must agree for the two rotated choices, with a common clock window and gain. Test the two readings O₀ and O₂ and the same sweep difference in both directions.

| Candidate and comparison | Axes 0,1 | Rotated 45° | Ratio |
|---|---:|---:|---:|
| Raw words, one stop | 1/51 | 13/51 | 13 |
| Within singlets, one stop | 1/136 | 1/34 | 4 |
| Raw operators, A then B increment | 71/1632 | 39/136 | 468/71 |
| Within singlets, A then B increment | 1/68 | 11/272 | 11/4 |

The first row uses ordinary unfiltered frequencies. The last three are operator variances under specified coherent implementations. In particular an increment variance uses the norm of (OU−UO) on the preparation, squared and averaged. It cannot be obtained by subtracting the outcomes of two independently launched trials. The first row alone could describe anisotropic detector noise. For any mixture of the odd projector and uniform even sector, the one-stop raw variances interpolate between (0,1/4) and (1/12,13/48). The compressed ones interpolate between (0,0) and (1/32,1/8). No mixing weight restores equal nonzero variances.

**All delays within the singlets.** The simultaneous reversal of all six holders changes every z to its negative. Every X and both layers commute with this mirror, hence with Z on the singlets. The reference is scalar on each parity sector. It follows by cyclicity that tr(ρ[Xᵢ(t),Xⱼ(t′)])=0 for all visits and all linear filters. A nonzero canonical ordered response on distinct overlapping windows cannot be calibrated by multiplying this signal by any finite common gain. For example the [scalar derivative comparison](../row_28/current_field.md) has commutator −i∫(f″)²/(2π) for smooth compact clock windows f and f′ in the increasing-m convention. Using the same window twice would give zero even for the target.

**A control using the same terminal question.** Supply a coherent phase exp(−itX₀), serve A, then read the original O₀. For Pᵢⱼ the odd projector of a pair, X₀=(P₀₅−P₁₄)/4 on the singlets. The phase can be evaluated with two opposite partial exchanges. The derivative i⟨[X₀,A†X₀A]⟩ vanishes on the balanced preparation and equals 1/96 on the determinant product 012|345. Instead apply the diagonal phase exp(−itO₀) on the full words. The balanced derivative is **1/204**. That intervention can leave the singlet sector. Both phase controls require additional operations across mirror pairs. The test directly runs them on all 90 words at t=±10⁻⁴. Terminal means without an intervention cannot decide which operator implements their quantum fluctuations.

## 2b · Scope

The [five-holder port survey](five_chart.md) fixes three independent displacement directions through the enrolled ports. In that calibration the same port differences are used for all preparations. The [three-dimensional range test](../row_27/range_dimension.md) distinguishes preparations. The [affine metric](../row_28/affine_patch.md) permits conformal gain changes with zero local trace-free strain at fixed chart. None of those identifications supplies a measured change of two freely carried proper arms. Here the shapes are measured in colour-comparison units. The tests exclude the common-gain identification on these readers and references, leaving other operational arm comparisons open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.strain_span` from the repository root.
