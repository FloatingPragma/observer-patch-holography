# Do four preparations fit in a plane?

**The four responses need three spatial coordinates in each of two
specified distance models.** This is a statement about distinguishable
preparations. Locating physical events in three dimensions would also
require identifying these coordinates with independently calibrated
translations or signal ranges.

[Receipt and source hashes](range_dimension.json) · [Reader](range_dimension.py)
· [Independent checks](test_range_dimension.py)

## 2a · Read the terminal reports first

Use `plus, phase, twinA, twinB` in this order on the six homes of
[group 4077605815](../row_26/response_ranges.md). On the two-sweep release
at matched write four, homes 0,2,3 and separately 1,4,5 compare their
eight joint lower-bit frequencies. From each row subtract the blank
\(2\,\mathrm{diluted}-\mathrm{centre}\). This works by linearity since
the diluted launch mixes the centre and uniform placement equally.

| Supplied field | Fourth singular value at 0,2,3 | At 1,4,5 |
|---|---:|---:|
| 0 | .00198304 | .00174014 |
| −1 | .00077562 | .00067689 |

Under the common **linear** response model on two private answers, the
four by eight array factors through the four real entries of a Hermitian
two by two matrix. Rank four forces independence of all four launch
matrices. Dividing each by its positive trace leaves four affinely
independent three-component vectors. Rank alone selects no distance.
Replacing the four launches by `minus, centre, plus, phase` lowers the
rank since `centre` is the equal mixture of `minus` and `plus`. The fourth singular
values then fall below \(2\times10^{-10}\).

If each original frequency is accurate to \(10^{-5}\), including both
blank ingredients, the operator error is at most the Frobenius bound
\(4\sqrt{32}\,10^{-5}<.000227\). This suffices in all four panels.

## 2b · Check the two distance formulas

**Normalized collisions.** Use the independent [neutral sign protocol](../row_26/neutral_collision.md).
It measures single-copy odd rates and products of two signs on separately
staged neutral registers. It changes the stock and exterior for the copy
comparison. Matching the launch matrices is required. Reconstruct
\(C_{ij}=p_i q_j+q_i p_j-2r_i r_j-J_{ij}\) from those signs. Its
smallest absolute eigenvalue exceeds .00625. Omitting the two-copy phase
products \(J\) collapses the rank to at most three. The normalized matrix
\(C_{ij}/\sqrt{C_{ii}C_{jj}}=\cosh d_{ij}\) has determinant −.029296875
to the precision shown. A hyperbolic plane at this normalization has
Lorentz Gram rank at most three. The three-dimensional hyperboloid fits.

For per-reading error \(e\) on each single odd rate and product mean,
the errors on \(p,q,r,J\) are bounded by \(e,5e/3,2e/\sqrt3,3e\).
Using \(0\le p,q\le1\) and \(|r|\le1/2\) gives at most
\(11e+6e^2\) per entry of \(C\). At \(e=10^{-4}\), four times that
bound is below .00625. No normalization is needed for this rank test.

**Equal-lag surface response.** Use only the six [predicted readings](conformal_echo.md)
\(R_{ij}\). Set \(D_{ij}=1/R_{ij}-1\), with zero diagonal. At the
first preparation form the displacement Gram matrix
\(G_{ij}=(D_{0i}+D_{0j}-D_{ij})/2\). Its eigenvalues are
.137204, .425443 and .864644. Hence the Euclidean filter points are
noncoplanar as well. A two-dimensional Euclidean model with this same
response function fails. For error \(\delta=.004\) per normalized
response and minimum reference response \(m>.4098\), the operator error
is at most \(4.5\delta/[m(m-\delta)]<.109\). The two surface quadratures
disagree with the predicted responses by less than .000194 on the
larger 21-pair set. They use the inferred spatial settings as inputs.

These tolerances are sufficient, with total errors including calibration
and rounding. The records are computed probabilities and the surface
replay is a numerical integration. No experimental precision on an
independent physical field or travel time is inferred.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.range_dimension`.
The optional surface replay is described in [the clock comparison](conformal_echo.md).
