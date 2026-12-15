# Ten range readings for the whole boundary

**A centre and four neighbours suffice for one leading curvature measurement in three spatial dimensions.** Four ranges go from the centre to the neighbours and six join the neighbours. The combination below allows the stations to move. It requires neither a fit of the force nor equal curvatures in different planes. It does require measurements of geodesic distances on the same physical rest section.

[Computed ranges and controls](tetra_ranges.json) · [Calculation](tetra_ranges.py) · [Tests](test_tetra_ranges.py) · [Finite algebra in Lean](TetraRanges.lean) · [Curved vacuum check](vacuum_tetra.md) · [Precision](range_precision.md)

## 2a · What C and D would record

Match one central event on C's clock and the same four neighbouring events on each trial. Identify them independently on D's records. Each survey uses a specified instantaneous rest section and a length calibration independent of the source. Write \(D_{ij}\) for the ten **squared** spatial geodesic distances, using 0 for the centre. Control detector offsets, out-of-section time delays and the correspondence between observers. A path count by itself cannot establish these distances. A null round trip measures an optical range, which requires a separate conversion if clocks or paths change.

Test a regular tetrahedral reference of radius r. For each pair among the four neighbours form \(G_{ij}=(D_{0i}+D_{0j}-D_{ij})/2\), including the diagonal with \(D_{ii}=0\). Use the all-ones column e. Let T have three orthonormal rows perpendicular to e. Here they are the rows of the transposed unit bearings multiplied by \(\sqrt3/2\). Compute

\[
 L=e^TGe=4\sum_i D_{0i}-\sum_{i<j}D_{ij},\quad
 z=TGe,\quad H=TGT^T,\quad L_* = L-z^TH^{-1}z .
\]

Require H positive definite, with smallest eigenvalue of order \(r^2\). Then \(L_*\) is the minimum of \(w^TGw\) over \(e^Tw=4\), or \(4\det G/\det H\). The normal equations determine w from the ten readings alone. Neither estimated coordinates nor a chosen tangent chart enter the calculation. [Lean](TetraRanges.lean) checks the finite contractions and block calculation.

**Size of this experiment.** At a nondegenerate Euclidean reference, four points have six freely varying distances. Five have ten distances and nine independent position changes after removing translations and rotations. The four independent vectors from the centre would have to fit three dimensions. The rank-three Gram condition has nonzero derivative with respect to each of the ten ranges at this regular reference. Dropping any one therefore loses the first-order check against unrestricted position changes here. This is a minimum for this class of range-only tests, allowing all points to move.

## 2b · Why the residual measures curvature

Assume a smooth convex neighbourhood on a three-dimensional Riemannian rest section. In normal coordinates at the centre take actual displacements \(Y_i=r n_i+O(r^2)\). The four limiting unit directions are the sign triples of positive product divided by \(\sqrt3\), up to a common rotation. The [geodesic distance expansion](https://arxiv.org/pdf/0903.2087#page=21) with positive curvature on a sphere gives

\[
 D_{ij}=\|Y_i-Y_j\|^2-\tfrac13\mathcal R(Y_i,Y_j,Y_j,Y_i)+O(r^5),\qquad
 G=YY^T+\tfrac16[\mathcal R(Y_i,Y_j,Y_j,Y_i)]_{ij}+O(r^5).
\]

For the Euclidean part alone the minimizing vector is \(w_0=e+O(r)\) with \(Y^Tw_0=0\), since \(TY\) has a bounded inverse after dividing it by r. Adding the order-four correction changes the minimizer by \(O(r^2)\). This changes its quadratic value by \(O(r^6)\) relative to evaluating at \(w_0\). Thus the unknown Euclidean drift cancels. In contrast, L alone contains \(\|\sum_i Y_i\|^2\) at the same order as the signal.

The second moment \(\sum_i n_i n_i^T=4I/3\) gives \(\sum_{i<j}\mathcal R(n_i,n_j,n_j,n_i)=8R^{(3)}/9\) for any curvature operator. Here \(R^{(3)}\) is the spatial scalar. Therefore

\[
 L_*=\tfrac8{27}r^4 R^{(3)}+O(r^5),\qquad
 \widehat R(r)=\frac{27L_*}{8r^4}.
\]

Use \(2\widehat R(r)-\widehat R(2r)\) for order-two accuracy **only** for a common smooth family of positions and metric with the same expansion at both scales. Independent order-two drifts in position need not cancel the remaining order-one bias. A finite observation requires a bound on the remainder. For a constant-curvature reference the [cosine comparison](vacuum_tetra.md) instead keeps the exact radius dependence and can remove one common additive calibration error with two radii.

## Tests that distinguish the alternatives

The supplied curved controls use independently computed geodesic lengths with a prescribed perturbation of order \(r^2\) to the four normal coordinates. Their radii .02 and .04 use their own common unit.

| Control | Target scalar | Uncorrected at .02 | Corrected at .02 | Both radii |
|---|---:|---:|---:|---:|
| Euclidean space | 0 | 4.875 | 0 | 0 |
| Unit three-sphere | 6 | 10.762 | 5.886 | 5.997 |
| Unit hyperbolic space | −6 | −1.011 | −5.885 | −5.999 |
| Unit two-sphere times a line | 2 | 6.829 | 1.954 | 1.999 |
| Hyperbolic plane times a line | −2 | 2.921 | −1.954 | −1.999 |

The uncorrected reading even gets a sign wrong. For comparison, with the [actual prepared v4 signs](rim_refocus.md) the algorithm receives ten distances reconstructed from each set of idle and reversed phase counts. It subtracts the two self offsets before forming G. **All twelve estimates have magnitude below \(4\times10^{-8}\)**. The [pair identity](pair_flat.md) predicts exact zero for that reader, even on misfocused copies, because the subtraction returns ordinary three-dimensional chords. The [first six transmissions](first_six.md) also finish before the change can reach them. This experiment cannot distinguish gravitational curvature with those distances. It establishes no bound on the strength of gravity.

For calibrated final off-diagonal squares each within \(\epsilon\) of an ideal flat regular survey, \(|\Delta L|\le22\epsilon\), \(\|\Delta G\|\le6\epsilon\) and \(\|z\|\le12\epsilon\). The receipt uses \(22\epsilon+144\epsilon^2/(4r^2/3-6\epsilon)\) as a conservative bound on \(|L_*|\) for positive denominator. The [sharp bound](range_precision.md) distinguishes raw and corrected ranges. The illustrative .000034 tolerance from the earlier quiet survey is not an achieved source-comparison precision. Even an error of \(10^{-8}\) in each final square admits a scalar error of .29 at .04. The launch length unit has no demonstrated conversion to a horizon radius.

## The link to the Einstein premises

Use the same smooth family and a fixed physical volume \(4\pi r^3/3\). The [small-ball formula](spot_metric.md) gives, for a variation with uniform differentiable remainders on that family,

\[
 \delta A|_V=-\frac{2\pi}{15}r^4\,\delta R^{(3)}+O(r^6)
            =-\frac{9\pi}{20}\delta L_*+O(r^5).
\]

The radius label is common and fixed. At every dial setting require the same leading tetrahedron up to rotation, with position errors and their dial derivatives of order \(r^2\). An unknown leading shear would mix other curvature components into the slope. The proper radial coordinate of the equal-volume boundary differs from r by \(O(r^3)\), immaterial at this order. A [fixed-volume stationarity test](https://arxiv.org/abs/1505.04753) thus compares \(\delta S_{\rm matter}\) with \((9\pi\eta/20)\delta L_*\) for the same region, stress and observer, with independent η. A first-order term of smaller order than the error cannot be inferred. The GH sign entropy of a fixed pair has no established assignment to this shrinking family. For smooth finite stress the leading entropy response must grow by a factor of sixteen on doubling r. Counting the very same unscaled GH bit both times fails this test.

At a reference with zero extrinsic curvature at the event, the Gauss constraint gives \(2\,\delta G_{uu}=\delta R^{(3)}\) in the aligned normal frame. A general slice requires the variation of the squared trace minus the squared norm of the extrinsic curvature as well. For example a spatially flat expanding FLRW slice has zero intrinsic scalar but \(G_{uu}=3H^2\) in cosmic proper time. In a unit de Sitter comparison on a totally geodesic section the reference scalar is 6. Subtract the vacuum term before comparing to an added source at fixed cosmological constant. On the conformal small-ball branch in natural units, \(\delta S_{\rm matter}=(8\pi^2/15)r^4\delta T_{uu}+o(r^4)\). A verified balance to leading order then gives \(\delta G_{uu}=(2\pi/\eta)\delta T_{uu}\) about the common vacuum. This is one projection. It needs common calibration and sufficient frames or a separate symmetry argument for the full equation. See [OPH stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean), [moving and resting surveys](moving_shell.md) and [the Newton prediction](paired_surveys.md). No conversion of the colour detector into a physical geodesic instrument, absolute gravitational strength or inverse-square measurement is assumed.
