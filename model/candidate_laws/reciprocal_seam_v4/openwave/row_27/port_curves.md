# A sixth station distinguishes two curvature fits

**Two fresh ranges select the hyperbolic fit over the spherical fit. A third excludes the hyperbolic fit too.** This is a test of interpreting pulse fronts as direct geodesic lengths on a common static slice. The first five stations were selected for clear pulses. The sixth was selected for accessible disjoint returns. These comparisons check geometric consistency on that sample.

[Five-station experiment](port_clocks.md) · [Exact transfers](port_curves.json) · [Calculation](port_curves.py) · [Feedback and geometry checks](test_port_curves.py)

## 2a · The added measurements

Site 5 is holder **1549354384**. Use ports 1, 3, 10 and any two-port coverage at each end as before. Its three incident faces are all distinct and disjoint from the original fifteen. The calculation adds twelve local records on the same Level 202 registration, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups on the archived chart. Keep matter fixed and continue the same free field, signed launches, mirror settings and local writes.

| Old site | 0 (K) | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| First odd return, either sender | 6 | 4 | 4 | 8 | 8 |
| First even return, either sender | 7 | 5 | 5 | 9 | 9 |
| Inferred leg in K writes | 3 | 2 | 2 | 4 | 4 |

Take the earliest resolved contrast among the four combinations. The exact first transfer on each channel uses at most three seam crossings. Independent signed feedback checks the first coefficients through nine writes. For every choice of two ports per end, some combination on each leg has both leading coefficients at least 1/344373768 in either direction. Absolute error ≤10⁻⁹ per normalized contrast resolves that front. A single port can miss it.

Keep the previous timing hypotheses, including one local write for mirror self response. The one-write gap at 5 against an old mirror fixes its rate. The reverse gap fixes its turn delay at zero. Reciprocity then fixes its sender delay at zero. This uses no clock synchrony. The unequal fronts agree under change of sender.

**A routing control.** Remove the signs and weights and count the fewest seam crossings between the two triples of faces. On the 48-face registration **all fifteen two-port front times** equal this count plus one write. A flux kick first changes its own potential after one write. Each subsequent step reaches at most one more adjacent face. Every route up to three crossings lies inside this chart. The [comparison](test_port_curves.py) checks that no whole two-port block cancels at that earliest possible step. A single port can still be blind. A reciprocal network of ordinary local transfers therefore reproduces even the times that fail the geometry tests below. The sign and gain records contain more information than this count.

## 2b · What the old lengths permit

Assume one common conversion to geodesic distance and use K units. Write z for inverse curvature radius. The cyclic pentagon has sides 2, diagonals 3 and φ=(1+√5)/2.

* **Round three-sphere.** The [cosine Gram](port_clocks.md#2b--clock-comparison-and-distance-control) has its row-sum zero at .73 < z < .74. This is the only fit by shortest arcs. For 0 < z ≤ π/3 the row sum decreases. The other two eigenvalue pairs are twice φ sin² z − φ⁻¹ sin²(3z/2) and twice φ sin²(3z/2) − φ⁻¹ sin² z, with the factor two applying to each whole difference. Both are positive since 1 < sin(3z/2)/sin z < 3/2 < φ. Rank at most four therefore requires the zero row sum. The five unit vectors sum to zero and span four dimensions. No hemisphere, even closed, contains them. This fit already fails a requirement of one small convex ball.
* **Hyperbolic plane or three-space.** On a circle of dimensionless radius ρ in a totally geodesic plane, the hyperbolic cosine rule gives sinh z = sinh ρ sin(π/5). The diagonal requires sinh(3z/2)/sinh z = φ. The ratio increases from 3/2 to infinity since x coth x increases, giving .614 < z < .615. This fixes z even without assuming a circle. The cosh Gram of five points in hyperbolic three-space has rank at most four by the hyperboloid model. Its row sum is positive and its two nonconstant Fourier pairs are the negatives of the spherical differences above with sinh replacing sin. Only the pair vanishing at this same ratio can be zero.

## Two legs and one held comparison

Compare 25 and 45 first. Together with 24 the triangle has sides 2, 4, 3. On the sphere the perimeter cannot exceed 2π/z < 8.61, by the triangle inequality through an antipode. The measured nine excludes it. A triangle with these sides exists in the hyperbolic plane by the strict triangle inequalities. It can be attached at the existing edge 24. One added distance alone, at most four here, is below π/z and cannot do this discrimination.

Now use **35**. In hyperbolic space write h(d)=sinh(zd/2). In the Poincaré ball this equals the Euclidean chord divided by the product of the two endpoint factors √(1−|x|²). Euclidean Ptolemy therefore gives

    h(24) h(35) ≤ h(23) h(45) + h(25) h(34),

where arguments name edges. Substitution requires

    sinh(3z/2)/sinh z ≤ 1 + sinh z/sinh(2z).

For every z>0 the left side exceeds 3/2 and the right side is smaller. No pair of the five added ranges suffices to exclude the hyperbolic fit if collinear extensions are allowed. Every such triangle satisfies the weak triangle inequalities. Three is sharp in this class.

Keeping the original pentagon exact, errors up to .1 in each fresh calibrated leg still give spherical perimeter ≥8.8. Over the hyperbolic bracket the Ptolemy left side before division exceeds 1.59 while the right stays below 1.52. These are conditional length tolerances, separate from contrast resolution.

The comparison excludes these simply connected constant-curvature distance models on this apparatus. Variable curvature, indirect paths, nonuniform speed, nontrivial topology or different physical clock calibration remain open. The result establishes neither a curvature sign nor a gravitational redshift.

From RER, add `--mounted` to the first command for the archive check.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.port_curves"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_port_curves"
~~~
