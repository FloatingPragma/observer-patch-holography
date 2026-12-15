# Can four face areas and a volume predict the local source?

**Two preparations give exactly the same four face areas and volume. Both local exchange scores increase by .0004 between them.** The faces here are reconstructed from colour disagreements on one set of four sightings. This rules out using those five geometric numbers alone for the area term with either specified entropy. The measurements do give an efficient way to recover both source readings across a visit.

[Observer probabilities](mixed_area.json) · [Protocol](mixed_area.py) · [Proof for all affine calibrations](ruler_area.py) · [Tests](test_mixed_area.py) · [Different clock choices](../row_27/order_ruler.md) · [Curved faces, angles and independent tag readings](curved_faces.md) · [Same geometry with a six-letter variation](return_survey.md)

## 2a · One comparison across two records

Use the Level 4 guide 288–291–290–481–483–480, numbered 0…5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the charges equal and exterior fixed. A serves 12 and 34, B serves 01,23,45. Count continuing records including waits. Use the [survey reference](survey_kernel.md) and fresh matched releases. All probabilities are calculated follow-ups with supplied preparations and detectors.

Choose one common basis uniformly from [four settings](one_visit.md). Immediately before A let 481 and 483 report their letters. Immediately after A let 291 and 290 report theirs. Retain all 81 words, arranged by holder index 1,2,3,4. Compare after delivery. No observer supplies a common time. Independently read the ordered 27 labels on triple 123 before A or 432 after A using undisturbed copies.

Write cᵢⱼ for a match probability between two of the four answers and pᵢⱼ = 1−2cᵢⱼ. The ordered scores at the requested records are

    q₂ before A = p₁₂ + 2p₂₃
    q₃ after A  = p₃₄ + 2p₂₃.

For example, give 290 the number 3 minus twice the 12 match indicator minus four times the 23 indicator. The average predicts the first score. An error ε on each match costs at most 6ε per score. For the [earlier hidden variation](past_price.md) at count 1 the six odd slopes in lexicographic order are (0,2,−2,−2,2,0)/99. Both scores here change by −4/99 per unit variation. They refer to **different stops**.

### 1 · Why the two predictions work for any launch

Let Pᵢⱼ=(I−swapᵢⱼ)/2, Tᵢⱼ=I−(1+i)Pᵢⱼ and L=T₁₂, R=T₃₄. The early projectors on 34 commute with the late projectors on 12 pulled back through A. Their joint law equals a comparison after L and before R. This is a calculation of the records with both contacts served. On this cut the four-basis match reads (I−Pᵢⱼ)/2. The first identity now follows from the order of the contacts. For the second use

    P₂₃ + 2 T₂₃† P₃₄ T₂₃ = P₃₄ + 2 T₃₄ P₂₃ T₃₄†

and pull back through R. Substitution of swaps verifies the identity, as does direct multiplication on the 81 words. The tests separately apply the early projectors, both turns and the final detector.

## 2b · The proposed geometry and the stationarity test

Assign squared lengths sᵢⱼ=2 Pr(different letters)=1+pᵢⱼ. These are mean squared Euclidean distances between unit letter indicators on the same copies. They admit a Euclidean realization by concatenating the indicators weighted by square roots of word probabilities. Positive probability for every word gives a nondegenerate tetrahedron on four sightings. This alone says nothing about the embedding dimension of a larger population.

Test the tetrahedron's interior volume V and its four face areas as the complete geometric data of a region. Take **one** [ordered triple entropy](survey_kernel.md) at a time as its bulk term. At the supplied reference its first derivative in nats is β δq with β≈1.208833245. Neither adding overlapping entropies nor assigning an absolute energy is required. The identification of a tetrahedron with either physical region is the hypothesis at risk. This is a different ruler from the population survey.

In edge order 12,13,14,23,24,34 the reference odd probabilities are approximately

    (.089494967, .277951693, .420727470, .079194980, .277951693, .089494967).

To change an edge by δ>0 replace 3δ/2 of the whole ensemble from the uniform reserve by a uniform odd pair with uniform spectators. For δ<0 use 3|δ| and a uniform even pair. Each replacement leaves the other pair means unchanged since its one-site marginals are uniform. Mix these replacements on disjoint shares. Prepare the changed part before A by applying L† to its prescription on the cut. Ends 0 and 5 remain uniform on that part. This is an explicit change of the supplied input. The exchange law stays fixed. Every reported case uses less than .0015 of the ensemble from a reserve above .0025.

| Change from reference | Each δq | Change in each ordered entropy, nats | Change in total area |
|---|---:|---:|---:|
| All faces fixed, lower | −.0002 | −.000242069 | 0 |
| All faces fixed, higher | +.0002 | +.000241465 | 0 |
| Near control | +.0004 | +.000482935 | +.000005886 |
| Far control | +.0004 | +.000482988 | −.000015190 |

All four preparations keep V≈.1524652514, with reference area ≈2.0695048393. The receipt includes the reversed controls. The numbers in the table compare each preparation to the reference. Probabilities and scalar readings in the receipt are rounded in units of 10⁻¹². Equality of the target volumes and faces follows from the equations below. Rounding a launch can only approximate it.

The .0004 gap requires per-arm match errors below 1/30000 to distinguish the scores by the above bound. At either matched endpoint the exact entropy difference from reference is β δq less the relative entropy of the changed labels against their reference. That correction lies between zero and .00000926. Indeed the sum of the six squared changes in p is below 10⁻⁷. The corresponding squared matrix norm before contraction is that sum divided by 18, by orthogonality of Pᵢⱼ−I/3. Tracing one trit costs at most a factor three on the squared norm. Projection to labels cannot increase it. The reference label probabilities exceed .0018, so the elementary chi-square bound gives the stated error. The finite entropy signs and the exact opposite first derivatives agree. An experimental claim of equality would separately need tolerances on the geometry.

### All affine squared-length calibrations

Consider sᵢⱼ=λpᵢⱼ+μ with λ nonzero, either sign, giving a nondegenerate Euclidean tetrahedron. Opposite edges 12/34 and 13/24 have equal reference odds. For the simple unrotated modes before B, reflection fixes each ray. The conjugate of a ray and its evolution through B are on the same simple eigenspace of BA, since the sweep AB is unitary with symmetric turns. Consequently the rays obtained by applying L or R to the pre-A ray are conjugate up to phase and also related by reflection. Real swap expectations agree. Common colour rotations preserve them. See the [mode check](../row_27/interval_ruler.md).

Allow symmetric changes and call the six squared lengths (a,b,c,d,b,a). The two scores equal (a+2d−3μ)/λ. Direct Gram and triangle determinants give

    h = 2a+2b−c−d,     g = cd−(b−a)²,     144 V² = h g,
    U = 4ab−(a+b−c)²,  W = 4ab−(a+b−d)².

Each face has area √U/4 or √W/4 with two of each. Here h is four times the squared separation of the 14 and 23 midpoints and is positive. Form the Jacobian of (hg,U,W,a+2d) with respect to (a,b,c,d). Symbolic differentiation in the test verifies that its determinant is h times a homogeneous cubic. At (a,b,c,d)=(p₁₂,p₁₃,p₁₄,p₂₃)+z the cubic reduces to a quadratic in z, approximately

    −.053309 + .51766 z − 2.79138 z².

Interval evaluation at 0,1,−1 encloses the coefficients and proves the discriminant below −.32. Scaling by λ with z=μ/λ preserves nonvanishing. By the inverse function theorem the two equal scores can therefore vary locally **with V and every face area fixed**. The positive reserve realizes an open set of the required changes. Even an arbitrary function of all four areas and volume would be constant on this curve. With a constant ruler the same conclusion holds immediately.

### Finite realization and controls

For s=1+p the code solves for the four squared-length increments with targets (0,0,0,±1/5000) in the four outputs above. It encloses a root for every reference in the survey intervals. The fixed inverse Newton map sends the box of radius 2×10⁻¹⁰ about the numerical answer strictly inside itself with row-sum bound below .001. The residual uses Simpson's formula on the derivative along a straight segment, exact for these cubics.

For the near control change p₁₂ and p₃₄ by u−2v and p₂₃ by v. For the far control change p₁₄ by v and p₂₃ by u/2. Solve for v at the original volume. The determinant is strictly monotone in v on the verified box and brackets the target for |u|≤.0004. The two area derivatives per unit u at zero are +.01468567 and −.03801885. The controls show that the area instrument can resolve a response of either sign.

**Consequence for gravity.** This excludes the proposed identification on these records. It does not establish a physical change in proper volume or a failure of fixed-volume stationarity for the OPH region. Shape, clock comparisons and additional boundary records can distinguish preparations that the four areas miss. Establishing which of those records defines the physical region remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.mixed_area"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mixed_area"
~~~
