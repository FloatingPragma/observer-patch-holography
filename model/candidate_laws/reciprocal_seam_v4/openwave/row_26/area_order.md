# Does one ordered survey determine the area gain?

**Ordering strengthens the test but leaves every sufficiently large gain possible.** A single signed pulse already separates a pair of individually admissible readings from one common ordered reading. The extra hypothesis is about **each attempt**. Increasing mean areas on independently surveyed balls do not imply it.

[Calculation](area_order.py) · [Values](area_order.json) · [Checks](test_area_order.py) · [Four pulse modes](area_modes.md)

## 2a · A comparison at two rims

Use the same C and D signs, clock labels and finite quadrature as [the single-rim test](area_modes.md). Require a single fixed measurement of one collective launch, including misses. Its answers \(Z_r\) lie in [0,1] and increase weakly with reference radius r on every trial. Their means are area divided by the blank horizon area, each rim at its own matched proper volume. A positive radial allocation of unit total weight would suffice. Neither the v4 sign comparisons nor the geometry of separate balls establishes such a measurement.

At \(\eta=44\), Inner and Outer can each reproduce the requested responses of the **whole family** separately with 100 equal pairs. Now prepare a real combination at the centre, narrow minus two thirds of wide. Normalize the packet to unit norm. The loss of mean score required by stationarity, per unit drive, exceeds the blank value by .299662 at Inner and .514667 at Outer. Call these excesses x,y. A common ordered survey would require
\[
 16x^2+16(y-x)^2/3+4y^2/3\le2 .
\]
The left side is **2.03648**. It stays above 2.01 with errors of .001 in each excess at fixed blank fractions. This is a precision requirement on the assembled numbers. No laboratory accuracy is claimed.

## 2b · Proof and a sharp bound

Split the answers into positive increments through the observed rims and a final remainder up to 1. The corresponding effects sum to identity. For each bin j write \(p_j\) for its blank weight, i.e. the increment of \(r^2\), including the remainder. In real packet coordinates orthonormal for the measured Gram matrix, write E for the energy form and \(J=P+M/4\) for the other [moment combination](six_marks.md). The required cumulative loss minus the blank is
\[
 B(r)=\frac{E-qJ}{2r\eta}-r^2 I,\qquad q=\sqrt{1-r^2}.
\]
Let \(B_j\) be its increments, starting and finishing at zero. Identify a symmetric matrix with its vector in the double-packet space using the Frobenius norm. Indeed, for unit modes x,y the two-pair vectors in the [signed expansion](area_modes.md) have overlap \((x\cdot y)^2\), just as \(xx^T,yy^T\) do.

Let \(S_j\ge0\) be the real compression of the bin effect to the single-packet space. They sum to I. On each observed bin the blank-to-double column restricted to these real modes must be \(v_j=(B_j+S_j)/\sqrt{2D}\). On the remainder it must be \(v_j=(B_j-I+S_j)/\sqrt{2D}\), since all columns sum to zero. Here \(D=1-\sum w_i^2>0\) for the angular weights. Each double block must dominate \(v_jv_j^T/p_j\) by positivity. Thus
\[
 \sum_j v_jv_j^T/p_j\le I .
\]
For the one pulse above, the first two excesses x and y−x are positive. Adding nonnegative single-packet rates can only enlarge them. The final column cancels their sum. Apply the inequality with blank weights 1/16, 3/16, 3/4 and \(D\le1\).

For the full family form \(L=\sum_j |B_j\rangle\langle B_j|/p_j\). If its largest eigenvalue is at most \(2D\), assign all single-packet probability to the remainder. The required columns then equal \(B_j/\sqrt{2D}\), including the remainder. For each observed bin use the rank-one effect from column \((p_j,0,v_j)\) times its transpose divided by \(p_j\). Complete by the identity minus their sum, positive by the displayed inequality. This constructs a score with the prescribed slopes.

Conversely, if the leading unit eigenmatrix T of L is positive and \(\langle T,B_j\rangle>0\) for each observed bin, project the column inequality onto T. The same positive-increment argument forces \(\lambda_{\max}(L)\le2D\). At equality this witness excludes every smaller η, since the positive projected excesses would all increase. Every larger η works by mixing with output independent of the launch at the blank probabilities.

| Rims in one record | Minimum η as D tends to 1 | Smallest eigenvalue of T | Minimum projected excess per blank weight |
|---|---:|---:|---:|
| 1/4 and 1/2 | 45.53579 | .1069 | .9527 |
| Add 3/8 | 45.67212 | .1083 | .6868 |
| Entire interval | 45.72829 | .1088 | .5197 |

The table gives numerical estimates of the limiting thresholds. For the entire interval keep the first and last bins. Integrate the outer product of
\[
 dB/d(r^2)=(J/q-E)/(4\eta r^3)-I
\]
against \(d(r^2)\) between them. This is the limit of the finite inequalities, and the same positive construction works as a density. The script uses elementary integrals checked by independent quadrature. The smallest projected interior density occurs at 1/2. Indeed \(J-E\ge0\) by the weight \((s-1/2)^2\), and differentiating gives a sign bounded above by that of \(1-4q^2+3q^3\le0\) on this band.

If one *also* extended this calibration all the way to the horizon with the same nonzero pulse, the positive projected excess density would grow as \(1/q\). Its square has divergent integral in \(d(r^2)\), excluding every finite η. The [tested clock window](../row_27/pulse_window.md) supplies no such extension. All thresholds here concern the specified linear readout and scalar entropy forecast. They leave nonlinear reconstructions from many records, the actual proper-area survey and the independent strength calibration open.

Replay from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.area_order`.
