# Could negative spatial curvature fit all six receivers?

On each q97 ruler, the fifteen pair prices at 5, 7, 18, 25, 35 and 52 exclude every simply connected hyperbolic three-dimensional chart if their square roots are shortest-geodesic distances. Combined with the [flat and round tests](CURVATURE.md), this excludes the three complete simply connected constant-sectional-curvature model spaces in three dimensions and their geodesically convex patches under that identification. A boundary that forces detours, nontrivial topology, variable curvature and other physical calibrations remain open.

Write the curvature as −t² with t positive. Two overlapping sets of stations cover the whole range.

| Bid | Cut in t | Lower bound for five-site determinant divided by t⁸ up to the cut | Lower bound for four-site inequality violation from the cut onward |
|---:|---:|---:|---:|
| 6 | 5.50 | 0.487 | 0.014 |
| 12 | 6.25 | 0.468 | 0.017 |
| 24 | 6.25 | 0.397 | 0.041 |

**Five stations at bounded curvature.** In the hyperboloid model, $C_{ij}=\cosh(t d_{ij})$ is the signed inner product of four-component unit vectors. Its determinant on the five sites 5, 7, 18, 52, 25 must vanish. From their signed bid books the [reader](hyperbolic.py) computes the Taylor coefficients of this determinant through power 152 of t with integer arithmetic. The first four even coefficients vanish. After division by t⁸ the polynomial is bounded below by its smallest Bernstein coefficient on the entire interval. If M is the largest squared distance on these five sites, product-to-sum bounds the absolute coefficient of degree 2m in the determinant by $120(25M)^m/(2m)!$. The remaining tail after division by t⁸ is below 10⁻²⁰ on each interval. The resulting positive lower bounds in the table exclude a hyperbolic three-space realization.

**Four stations at large curvature.** For each hyperbolic distance d form $s(d)=\sinh(td/2)$. In the Poincaré ball this equals the Euclidean chord length divided by one positive factor per endpoint. The factors cancel in the Euclidean Ptolemy inequality for four points. Thus $s(a)s(b)$ for the opposite edges 7–35 and 18–52 must be at most the sum of the products for the two other opposite pairings. Euclidean Ptolemy itself follows by inverting the other three points about the first and applying the triangle inequality.

Let g and h be the excess of a+b over the two alternative distance sums. Both are positive. After dividing by exp(t(a+b)/2)/4, the first product is exactly $(1-e^{-ta})(1-e^{-tb})$. The other two products together are at most $e^{-tg/2}+e^{-th/2}$. Starting at the stated cut, the increasing first expression strictly exceeds the decreasing upper bound by at least the amount shown. Rational square-root bounds and reciprocals of positive exponential Taylor sums certify the margin. This quartet alone rules out real hyperbolic space of any dimension in that range.

Run `python3 -IBS hyperbolic.py` for all three signed-book certificates. The curvature is indexed by the purchased work unit and the comparison is retrospective.
