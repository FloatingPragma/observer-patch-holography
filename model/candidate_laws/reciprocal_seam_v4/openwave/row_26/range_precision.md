# How accurately must the five observers agree on ranges?

**2b · Conditional geometry.** For the [centre and four rim arrivals](tetra_ranges.py), hold the radii and event identifications fixed. Let \(\epsilon\) bound each entry error of a symmetric table. Two cases matter.

* **Final** uses the ten squared ranges after offset removal, with zero diagonal.
* **Raw** uses the fifteen independently bounded comparisons including five self comparisons, before subtracting \((Q_{ii}+Q_{jj})/2\).

For a regular flat reference of radius \(r\) and \(0\le\epsilon\le r^2/3\), the exact worst absolute error of the scalar estimator is \(27C\epsilon/(8r^4)\), with \(C=22\) final or \(32\) raw. Independent error boxes at the two radii give the following bounds, rounded upwards.

| Table | Entry error | Radius .02 | Radius .04 | Twice inner minus outer |
|---|---:|---:|---:|---:|
| Final | 3.4 × 10⁻⁵ | 15,778.13 | 986.14 | 32,542.39 |
| Raw | 3.4 × 10⁻⁵ | 22,950 | 1,434.38 | 47,334.38 |
| Final | 10⁻⁸ | 4.641 | .291 | 9.572 |
| Raw | 10⁻⁸ | 6.75 | .422 | 13.922 |

To keep the combined scalar error below one unit, sufficient entry errors are **1.04 × 10⁻⁹ final** or **7.18 × 10⁻¹⁰ raw**. The extrapolation can reduce smooth finite-radius bias while amplifying independent range errors.

## Why the constants are sharp

For the four-by-four centre Gram matrix \(g\), the Schur residual is \(S=\min_{\sum w_i=4}w^Tg w\). At the regular flat reference the quadratic is \((4r^2/3)(\|w\|^2-4)\). Put \(L=\|w\|_1\ge4\). For final errors, the radial part of the quadratic costs at most \(4L\epsilon\), and rim errors cost at most \((L^2-\|w\|^2)\epsilon/2\). For raw errors the whole quadratic changes by \(-(-4,w)^T\Delta Q(-4,w)/2\). Thus the two error bounds are respectively

\[
 \epsilon(4L+3L^2/8),\qquad \epsilon(4+L)^2/2 .
\]

Subtract either from \((4r^2/3)(L^2/4-4)\). The result increases on \(L\ge4\) in the stated regime. The minimum at four gives the lower bound \(-C\epsilon\). Evaluating at all ones gives the upper bound \(C\epsilon\). Assign \(+\epsilon\) to radial entries and \(-\epsilon\) to all rim pairs and any raw self entries, or reverse every sign. The minimizing weights stay equal and both extremes are attained. Opposite signs across radii attain the combined error.

## Drifting reference controls

The same upper bounds apply around the supplied curved and drifting synthetic controls if the original and perturbed minimizing weights are positive. Both then have \(L=4\), so compare the two minima by evaluating each quadratic at the other's minimizer. With orthonormal contrast rows \(T\), put \(h=\lambda_{\min}(TgT^T)\), \(k=3/2\) final or \(2\) raw. The rim block error has operator norm at most \(2k\epsilon\) by row sums. The contrast projection removes the radial and common terms on both sides, giving \(\|T\Delta gT^T\|\le k\epsilon\). On just the left, \(\|T\Delta g w\|\le\epsilon(4+k\|w\|)\). Subtract the two minimizing equations. Since \(\Delta w\) lies in the contrast plane and each column of \(T\) has norm \(\sqrt{3/4}\),

\[
 \|\Delta w\|_\infty\le
 \sqrt{3/4}\,\epsilon(4+k\|w\|)/(h-k\epsilon),\qquad h>k\epsilon.
\]

The [checks](test_range_precision.py) verify a margin at both radii up to the larger tabulated error on the synthetic controls. The [calculation](range_precision.py) uses exact fractions for the regular bounds. Sharpness concerns unrestricted table errors around the regular flat reference. Measurements constrained to arise from a common Euclidean embedding need not attain them. No sampling, pilot calibration, point identification or expansion-remainder error is covered. A bound on sign frequencies would first need propagation to the appropriate table.
