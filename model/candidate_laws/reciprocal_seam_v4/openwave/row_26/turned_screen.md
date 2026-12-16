# Three orientations for one curvature comparison

**The six projected squares determine an arbitrary leading curvature response if they contribute to one calibrated metric. Requiring each orientation to report that metric independently forces the response to vanish.** A midpoint test separates two interpretations that agree to first order.

[Calculation](turned_screen.py) · [Synthetic controls](turned_screen.json) · [Tests](test_turned_screen.py) · [Finite projection identities](TurnedScreen.lean)

## 2b · What must be common

Use the orthonormal X,Y,Z frame of the [paired survey](screen_area.md). Its two surface maps are \(P_{X\pm}(x,y,z)=(x,y\pm z)\). Supply the cyclic Y and Z versions for the **same** stations, ruler units, rest section and source dial. Each map has its own smooth two-dimensional metric \(g_{i\pm}\), Euclidean at the blank. Suppose infinitesimal squared lengths combine as

\[
 g=\tfrac16\sum_{i,\pm}P_{i\pm}^*g_{i\pm}.
\]

Each ± pair already gives the Euclidean blank after taking its mean. Averaging the three means counts that length once. This rule is an additional calibration. For a chord in a convex normal neighbourhood, its squared distance is the minimum energy of paths over unit time. At the blank, the affine chord and all six projections minimize simultaneously. Differentiating the energy there gives the same squared-distance slope as averaging the six individual slopes, since the variation of each minimizing path contributes zero at fixed endpoints. Common endpoint motion adds the same flat variation on both sides.

## Which coefficients would work?

Let \(w=x\times y\) and let \(\kappa_{i\pm}\) be the six measured Gaussian curvature slopes at the origin. For cyclic \(i,j,k\) the projected areas are \(w_k\mp w_j\). The [opposite-sign chord tests](screen_curvature.md) therefore give

\[
 w^TKw=\tfrac16\sum_{i,\pm}\kappa_{i\pm}(w_k\mp w_j)^2,\qquad
 \kappa_{i\pm}=\tfrac32\big(\mathrm{tr}K-2K_{ii}\mp2K_{jk}\big).
\]

The inverse follows by comparing the diagonal and mixed coefficients. Six independently variable numbers are necessary for all symmetric K in this linear class. A cap \(|\kappa|\le B\) permits exactly the matrices with
\(|\mathrm{tr}K-2K_{ii}|+2|K_{jk}|\le 2B/3\) on every axis. A uniform error e on the six slopes gives operator error at most \(2e/3\) since the six area squares sum to \(4|w|^2\).

* An isotropic \(K=kI\) requires **every** slope to equal \(3k/2\). A fixed pair misses the axial bivector entirely. Requiring all three separate pair means to agree as quadratic forms leaves zero, by [agreement](TurnedScreen.lean).
* The average predicts \(\delta\mathrm{Scal}=2\,\mathrm{tr}K=\tfrac23\sum\kappa\), hence \(\delta A|_V=-(4\pi/45)r^4\sum\kappa+O(r^6)\) under the same small-ball hypotheses. Choosing the coefficients from a desired K would fit this result. A test measures them first.
* For the synthetic slopes (1,−2,3,4,−5,6), the held bivector (1,2,−1) predicts \(68/6\). Constant-curvature surface cosine laws at dial ±.0001 give 11.333331 and 11.333335 from the two chord contrasts. These check the signs and normalization only.

## A finite falsifier

Set all six surface curvatures to \(-t<0\) in normal coordinates. Compare the two unit endpoints Y and Z. Let D be their common **squared** distance in g and \(\bar D\) the average of the six individual squares. Any common path projects to six paths, so \(D\ge\bar D\). In fact

\[
 D-\bar D\ \ge\ \tfrac{16}{9}(1/2-a)^2,\qquad
 a=\frac{\operatorname{atanh}(\tanh\sqrt t/\sqrt2)}{\sqrt{2t}} .
\]

For each screen let m be its own geodesic midpoint. The two half-path energies through the projection of a common midpoint z sum to at least the individual square plus \(4|Pz-m|^2\) in normal coordinates. To see this, normal coordinates at m contract distances because the hyperbolic angular scale \(\sinh(\sqrt t\,r)/\sqrt t\) exceeds r. The endpoints have opposite tangent vectors there. Sum twice the two squared half distances and then use contraction again at the origin.

In the X pair the projected endpoints are collinear, so \(m=P(Y+Z)/2\). The other four projections are perpendicular unit vectors. Normalizing their hyperboloid sum gives \(m=aP(Y+Z)\). Since each pair averages to an isometry in squared coordinates, the least mean squared midpoint mismatch occurs at \(z=(1/2+2a)(Y+Z)/3\). Multiplying its residual by four gives the bound, about .009805 at \(t=1\) and asymptotic to \(t^2/81\) at zero. Thus a finite distance readout equal to the plain average fails the proposed common metric in this control.

[Five lattice orientations](port_turns.md) supply an alternative for the registered placements. The [finite leg comparison](../row_27/three_rank.md) checks which variations those observers could distinguish. Here the extra orientations, changed intrinsic surface curvatures and common metric rule are all supplied. A physical test needs the independently calibrated slopes and held distances on matching trials. No changed v4 geometry or gravitational strength follows from the algebra.

Run from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.turned_screen`.
