# Which area describes broad electric variations?

**An effective two-dimensional Maxwell description of the measured quadratic costs gives 1.527246230 to 1.527246231 square light ticks per reporting triangle.** The regular fully enrolled value would be 2.598076. At a gateway with no electric seam the two adjacent corner readings have to move together. Maintaining the same average difference then costs more on the available seams. This changes the optical area inferred for a broad variation.

[Measurements](record.json) · [Calculation](measure.py) · [Every-direction check](compare.py) · [One transfer and controls](README.md) · [Local action test](../../action_area/patch/README.md)

## Define the two comparisons without a distance scale

On the depth-12 survey, take the N = 3,269 reporting owners whose three corners all belong to surveyed faces. Fix the cyclic order of the three slots at observer 0. Carry these labels across a link by aligning the common slot, keeping cyclic order and reversing all three signs. Checking every join gives the same labels along every path on this aperture. There is no such assumption for the complete sphere.

Use rows (1,0), (0,1), (−1,−1) for the three signed directions in this frame. Stack the transported rows into B, giving BᵀB/N = H = [[2,1],[1,2]]. For outward electric changes e, include zero at a missing seam. Impose opposite signs on shared links and zero sum at each owner. The mean pair of differences is g = H⁻¹Bᵀe/N. A common change of frame just re-expresses these comparisons. Use a coordinate triangle of area 1/2 in this basis.

Let Π be orthogonal projection onto the allowed slot changes. Write C = BᵀΠB/N. Minimizing half the sum of squared outward changes at a fixed mean gives

    e_min = ΠB C⁻¹H g,    min ‖e‖²/2 = N gᵀK g/2,    K = H C⁻¹H.

Indeed e_min has that mean and is orthogonal to every admissible zero-mean change. Each internal seam contributes once and each border seam half. Requiring extendibility to a global circulation could raise the minimum. The following bounds include that possibility.

## Certify the projection

For each tested window take all reporting owners whose three faces have depth at most the named value. Floating point solves suggest test values rounded to millionths. Integer sums and rational arithmetic certify the inequalities regardless of solver accuracy.

* For a lower bound on C take two columns Y of face values. Let RY be their differences across the three slots, with orientation fixed by the measured rims. These telescope to zero per owner. They are restrictions of signed combinations of complete surveyed circulations, extended by zero face values elsewhere. Thus C ≥ H − (B−RY)ᵀ(B−RY)/N by the projection minimum.
* For the upper bound use one oriented variable per seam. Let m count its occurrences in the window, D be outward incidence on owners, W the two template columns on those links. Subtracting m⁻¹Dᵀp for any two columns of owner multipliers leaves every pairing with a divergence-free field unchanged. Thus C ≤ (W−m⁻¹Dᵀp)ᵀm(W−m⁻¹Dᵀp)/N, taking m diagonal. Missing seams contribute zero here.

The test checks both matrix orders and takes outward square roots. The two bounds meet to a billionth in the largest window. Three smaller windows have a wider gap. Both borders and which connections are enrolled matter.

## Which metric would reproduce these costs?

Use light distance T per comparison as the length unit. Assume one homogeneous two-dimensional Maxwell layer for the **coarse** electric and magnetic costs. Let U be its positive inverse metric on the two mean differences, P = 1/(2√det U) its area per owner in T², and u = TZ its positive action coefficient in these units. The divergence-free displacement is a rotated stream-function gradient. In coordinates with metric m it has components εⁱʲgⱼ/√det m, hence squared norm gᵀm⁻¹g. The electric cost per owner is uP gᵀU g.

The [phase comparison](../../action_area/README.md) gives 1/54 per squared seam change in the stated c4 convention. The minimum above therefore costs gᵀK g/108 per owner. The [paired transfers](pilot.py) give the magnetic coefficient 6/a on the 878 inner faces of weight a. Each is assigned 2a owner equivalents in this interpretation. For a uniform flux density within each such region the Maxwell coefficient is 1/(2auP). Testing equality on all zero-total fluxes determines the diagonal coefficients by taking opposite pairs on three or more faces. The proposed common layer therefore requires

    Pu = 1/12,      U = K/9,      P = √det C / (6 h²),     h² = 1/9.

Conversely these values reproduce both projected costs. This uniqueness holds in the stated class. The time scale comes from the measured kᵢ times the corner weights, the action comparison from the declared quantization. The model here describes the minimum at a prescribed mean. It makes no assertion of dynamical closure of the two means. The magnetic calibration uses the interior, the electric minimum the larger aperture.

| Maximum face depth | Reporting owners | P in squared light ticks |
|---:|---:|---:|
| 1 | 18 | 1.454791 |
| 4 | 256 | 1.626194 |
| 5 | 412 | 1.632342 |
| 8 | 1,291 | 1.484819 |
| 12 | 3,269 | 1.527246 |

All twelve windows are in the [receipt](record.json). The two values near 1.6309682414 do not select those windows. With all links enrolled C = H on a compatible patch. That gives the regular answer 3√3/2. On the largest measured window the required u is 1.70115 to 1.70116 times its regular value. For this P to represent the proposed area per cell would require T/c between 1.03339 and 1.03340 Planck times. The paper declares one Planck time per record. The discrepancy concerns this local optical interpretation.

## What do the free readings check?

Use the two rounded optimized face variations X normalized to unit mean gradients up to the reported residual. For each interior receiver form

    Γᵢ = (kᵢ/2) Σⱼ (−Gᵢⱼ)(Xᵢ−Xⱼ)(Xᵢ−Xⱼ)ᵀ,

where G is the Gram matrix of the signed rim columns. For any direction v put xᵢ = Xᵢv. Applying the scalar change −kG to x² gives at i exactly 2vᵀΓᵢv − 2xᵢkᵢ(Gx)ᵢ. Differences across a seam predict the signed change there after one comparison. Three choices of v recover the symmetric matrix. Direct staggered propagation checks 10,386 link comparisons. These are linear combinations of simulated launches, not a new stock preparation.

The face-weighted average Γ over the 878 inner faces gives 1/(2√det Γ) = 1.519947789 to 1.519947790. Exact positive-minor checks give **1.0021 U < Γ < 1.0075 U** as quadratic forms. This is a check of window, weighting and rounding sensitivity. With identical slot weights and exact optimizers the integrated equality follows algebraically. The comparison uses the same field coefficients.

There is no exact local metric of this form everywhere. Faces 125, 168 and 710 each have only two distinct neighbours. The exact potential normal equations there have zero right-hand side. The two difference vectors are proportional with opposite signs, so the unrounded Γᵢ has rank at most one. Small positive determinants from rounding cannot resolve that missing direction.

## Why the action comparison matters

Under the [three local paths](../../action_area/patch/README.md), one common microscopic coefficient u would satisfy (2+√3)u ≤ 10/54. Divide the 878 interior faces into groups of equal total weight. Give each face flux ±a with sign set by group. The allowed zero-total magnetic cost is 6Σa. Cauchy bounds it below by (Σa)²/(u Σ(Sᵢ/T²)), so the mean proper area per owner equivalent must reach 1/(12u) ≥ 1.67942. Assigning each rounded local estimate separately also fails on 400 faces. Compensating one flux on the other faces in proportion to their weights requires at least (1−aᵢ/Σa)/(12u) there.

Thus one common calibration cannot apply both to the measured short paths under their midpoint assumptions and to the broad minimum as a homogeneous layer. Changing a common clock conversion alone cannot reconcile the two. An effective coefficient can depend on how the field is averaged. Establishing proper area, a transfer across the entire screen and the [vacuum geometry](../../vacuum_source/front/README.md) requires further evidence.
