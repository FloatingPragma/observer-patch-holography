# How two surface readings locate a pair in three dimensions

**A second home can predict where both marks will be seen.** One length and two bearings align the frames. The maximum discrepancy across 11,778 placements is below \(3\times10^{-9}\) port lengths. Reversing the order at just one reference fixes where depth starts. Without that comparison both groups of marks can slide apart by the same amount everywhere.

This is a calibration of the spatial parts of a proposed 2+1 dimensional surface description and a 3+1 dimensional description of pairs. The phase readings are calculated with a supplied scalar response. The second home uses signed arrivals on the same registered bookings. This tests two readers of the same design. The archived journal contains no such optical experiment. The [physical clock check](screen_clock.md) and [field tests at these marks](../row_27/mark_fields.md) distinguish what still has to be measured.

[Reader](paired_screen.py) · [Results](paired_screen.json) · [Integer check](screen_counts.py) · [Bounds](screen_counts.json) · [Tests](test_paired_screen.py) · [Pair algebra](ScreenPair.lean) · [Depth](ScreenReflection.lean) · [Separation](ScreenCounts.lean)

## 2a · What each home is given

Use the radius 3,000 survey of Level 202 in `20261203-electric-seams-v1`, seed 2026120202. Run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The report numbers select alternative booked placements. Their order in a file has no time interpretation.

* Observer 0, offset 1597151118, uses the paired optical survey from the carrier motion construction. On two independent regular planar scalars divide the product at each positive lag by the simultaneous product at the same pair of settings. This removes stable gains. Take the first lag at four references, reports 0, 2388, 1631 and 977. Keep two comparisons to the reversed fifth pair 5385 for orientation. Supply neither the width nor spatial axes to the reader.
* Home 1597151106 uses the positive electric end of each of the two signed transfers on the final booking. Compare the terminal names as an unordered pair. Their file order differs from the transfer order on 270 reports. Integrate the three signed port counts from this home. Its calibrated unit vectors have mutual inner product \(-1/\sqrt5\). The integrated coordinates remain outside the optical fit. The common registrations and the selection of pairs are supplied.

## 2b · First recover both rulers

Let \(u,v\) be the two planar squared separations in units of the common squared width. Let \(h>0\) be delay in widths in the scalar signal units. With the continuous branch from zero lag, the product is

\[
 R=\sqrt{\frac{1+u}{(1+ih)^2+u}}\sqrt{\frac{1+v}{(1+ih)^2+v}} .
\]

A coincident return gives \(R^{-1/2}=1+ih\), here \(h=1\). The [separated test](screen_clock.md) recovers this ratio without coincidence. Write \(s=-h^2+2ih\), \(A=1/(1+u)\), \(B=1/(1+v)\). Then

\[
 (R^{-2}-1)/s=A+B+sAB.
\]

Real and imaginary parts give \(A+B,AB\). Thus the mean \(D=(u+v)/2\) and squared half-difference \(C^2=(u-v)^2/4\) are determined even when the channels are indistinguishable. See `timedPair` and `moments` in [ScreenPair](ScreenPair.lean).

In a common flat chart polarize D on the four references. Their Gram matrix in the three anchor displacements is \(\operatorname{diag}(3,1,1)/256\). The projections of a point against the displacements are \((D_{p0}+D_{0i}-D_{pi})/2\). The norm against the origin checks that the three coordinates suffice. A further direction would contribute its squared length to this residual.

**Which planar distances combined to give D?** Assume a common pair of linear projections. Write their squared forms as \(G+H,G-H\) in the anchor basis. The first five edges 01, 02, 03, 12 and 13 give zero contrast in the compatible lattice solution. These five linear constraints kill every entry of H except \(H_{23}=H_{32}\). Edge 23 gives \(C^2=4/256^2\), so \(|H_{23}|=1/256\). This leaves just one global exchange of the projections. Their relative eigenvalues are 0, 1 and 2. Both have rank two. Their different null directions determine two bisectors. The common axis and these bisectors give the form

\[
 u,v=(\Delta X)^2+(\Delta Y\pm\Delta Z)^2 .
\]

The [anchor proof](ScreenPair.lean) treats exact contrasts. In floating point the five nominal zeros have absolute residuals below \(4\times10^{-13}\). The integer argument below specifies when treating them as zeros is warranted.

## Which direction is depth?

Let q be the fifth reference and m the same pair with sightings exchanged. With signed half-separation Z, \(D(p,m)-D(p,q)=4Z_p Z_q\). Choose the side containing q as positive. Then

\[
 Z_q=\sqrt{D(q,m)}/2,\qquad Z_0=(D(0,m)-D(0,q))/(4Z_q).
\]

Only these two reversed responses enter the fit. They give \(Z_q=13/16,\ Z_0=1\). Of the four possible signed bisectors only one gives the difference \(-3/16\). The nearest alternative misses by \(1/16\). A tie would require another reference. Depth runs from .25 to 1.75 widths. This is half the separation of the registered marks in the proposed chart.

The predicted settings \((X,Y-Z)\) and \((X,Y+Z)\) are initially unordered. Require a repeated name to represent the same point with every partner. This identifies 1,176 sites and the last one by its partner. The 589 lower and 588 upper sites are disjoint. Thus even matching every repeated name permits translating the lower group down and the upper group up by a quarter width. Every ordinary product is unchanged. A reversed comparison then misses by .370. [ScreenReflection](ScreenReflection.lean) proves the ambiguity and its removal.

| Held comparison | Maximum absolute discrepancy |
|---|---:|
| Ordinary fifth column, first lag | \(2.89\times10^{-11}\) |
| Other 11,776 reversed responses, first lag | \(2.66\times10^{-11}\) |
| All six columns at twice the delay | \(4.37\times10^{-11}\) |
| Repeated surface settings, in widths | \(1.02\times10^{-11}\) |
| Second home's half-separations, in port lengths | \(1.03\times10^{-9}\) |

Many placements have equal readings. The first four columns and two orientation readings use 1,374 distinct first-lag codes. The two held columns add 7,820. A single isotropic return at D misses a later reading by .0409. All discrepancies here are numerical. For the second home, align the first centre and two centre bearings, setting scale only by the first nonzero centre baseline. One width is 27.220826 port lengths. No separation is used to set that scale.

## How much does rounding allow?

[Exact check](screen_counts.py) · [Numerical bounds](screen_counts.json)

The rounded optical inversion above can amplify error. For a separate existence and uniqueness check assume the same normalized gains, positive common first lag, common width, the calibrated port Gram and a reference with both squared counts equal to six. Each mark has three route counts summing to one. Their differences therefore have squared length \(1+1/\sqrt5\) times the integer sum of the squared differences. Let N be width squared divided by this factor. The two planar squares in width units are now \(n/N,m/N\). No integer condition on N is assumed.

The coincident ratio and the six-count edge give a trial \(h=1,N=512\). At that lag \(b=\Im(1/R)=2N/(N+6)\) on the edge. Explicit integer cross multiplication checks this trial on **all 70,668 comparisons at both lags**, using 9,194 distinct readings per lag. The complex discrepancy is below \(10^{-12}\) in each case. Both imaginary parts are negative, so dividing the squared-response residual by the magnitude of the recorded imaginary part bounds the ordinary discrepancy.

For any rival within that same complex tolerance the ratios differ from the trial by less than \(2\times10^{-12}\). The coincident derivative gives \(|\Delta h|\le3\times10^{-12}\). Use \(N=6b/(2h-b)\) on the reference, then propagate through the product with \(W=R^{-2}\), \(t=\Im s\), \(P=AB\).

\[
 P=\Im[(W-1)/s]/t,\quad
 U=u+v=\Im W/(tP)-2\Re s-2,\quad uv=1/P-1-U.
\]

The [rational bounds](screen_counts.py) use \(|R|>.49,\ P>.016\) on the first-lag comparison. N changes by less than \(3.19\times10^{-7}\). The possible change in \(NU=n+m\) is below .0001 and in \(N^2uv=nm\) below .082. Integer sums and products therefore agree exactly. [ScreenCounts](ScreenCounts.lean) checks the residual implication and uniqueness of the unordered counts. This certifies the distances within that lattice class. The width itself has finite precision.

## Where the inference ends

The [finite area comparison](screen_area.md) and [curvature test](screen_curvature.md) identify a spatial prediction to make on the same source. A [tagged relay](mark_relay.md) and [three sending homes](../row_27/three_homes.md) test which clock intervals can serve as ranges. The optical delay has yet to be calibrated against the observers' own continuing records on this preparation. The experiment establishes neither autonomous scalar propagation in v4 nor a source-dependent change of proper geometry.

From the repository root run the modules `paired_screen` and `screen_counts` with prefix `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.`. Replay uses the [paired data](screen_inputs.json.gz) and [induced contacts](screen_patch.json.gz). The optional extractors [screen_inputs.py](screen_inputs.py) and [screen_patch.py](screen_patch.py) take the folder containing the carrier motion survey files `slice.json`, `slice.npz`, `destinations.json.gz` and `pair_optics_source.json`. They check the source digests. Neither replay needs the original work directory.
