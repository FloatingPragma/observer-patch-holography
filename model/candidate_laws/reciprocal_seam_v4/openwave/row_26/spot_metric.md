# What area do nine terminal reports measure?

**G and H vary their colour correlation. A through I report where a released marker arrived.** Nearby launches become easier or harder to tell apart. Those differences define a three-dimensional geometry of the records. At cut 16, combining two reports that individually reveal nothing about the source reverses the inferred area response for both markers at zero GH flux. This rules out using the raw magnitude of distinguishability as a unique physical ruler on these comparisons.

[Calculation](spot_metric.py) · [All stops and holder IDs](spot_metric.json) · [Independent propagation](test_spot_paths.py) · [Curvature from the connection](test_spot_intrinsic.py) · [Reconstruction from frequencies](spot_counts.md) · [Source information](six_reports.md)

## 2a · What each observer does

Use the [nine registered holders](nine_markers.md) on Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [contact records](seven_registration.json) and [field ports](../row_27/aperture_clock.json) fix the local order. All probabilities below are simulated follow-ups. The archive supplies the contacts only.

Start at cut 1 with a [calibrated launch](spot_counts.md) on A,B,C,D,F. Each observer counts continuing writes, including waits. From 1 to 2 the contacts are CD and BF. Then come DE and AB, DG, GH, BC and GI, repeating in this order. Cut 12 counts eleven updates after launch. Use a fresh copy for each terminal reading. The alignment is supplied. One marker is always reported. Preserve the intervening alternatives. No transverse field step is applied.

* Independently of the launch, G and H use the [colour lottery](relay_entropy.md). They draw distinct names with probability w and the same name otherwise. The odd exchange frequency at launch is p=w/2. The uniform even and odd sectors have weights per direction (1−p)/6 and p/3.
* All other unmarked places have **one common** uniformly chosen background colour, independent of GH. A common rotation allows computing with colour 3. In a two-copy coherent test use the same spectator draw within a pair. On matched **unmarked** copies D is uniform and independent of GH when DG first acts. The G,H odd rate after that contact is s=(p+1/3)/2. At s=1/3 the logical entropy increases at ln 2 per unit s and the unresolved colour entropy falls at the same rate. This s calibrates the source. The tagged trial can change the later GH reading.
* On the marked copies replace one stock coherently by upper 4 or lower 5 with its reciprocal electric writes. In charge thirds these labels give 0 and −3 compared with +1 for a colour. For the mark on D take k=1 or 4 respectively. In order AB,BC,CD,BF,DE,DG,GH,GI and oriented as written, use (1,3,4,−1,−1,6−k,j,7−k−j). Keep the exterior at H,I equal to 1+j,8−k−j, with j=0 or 7−k. Other placements follow by transporting the electric difference along the tree. See the [compensated preparation](../row_27/live_range.md). Tag and j change the physical preparation.
* Propagate with the [registered exchange and electric price](../../SPEC.md#the-local-comparison). The separate [matrix exponential check](test_spot_paths.py) rebuilds every potential by moving the mark from D. In particular BF must be −1 in the stated orientation. The check corrects an initially reversed link and retains the earlier stop as a control.

## What the first ruler predicts

For the nine probabilities \(P_i(x,s)\) define the Fisher metric \(g=\sum_i dP_i\,dP_i^T/P_i\), where d changes the three launch coordinates. Embed by \(Y_i=2\sqrt{P_i}\). Project the spatial Hessians of Y perpendicular to all three tangents to get \(B_i\). In a full-rank region the Gauss equation gives

\[
 R=\sum_i \{(\mathrm{tr}\,g^{-1}B_i)^2-\mathrm{tr}[(g^{-1}B_i)^2]\}.
\]

Four positive bins of full rank would fill an open part of a radius-two three-sphere, with R=3/2 identically. Their scalar response would be zero even for changing probabilities. With more bins test the entire boundary of a small geodesic ball. In this metric the [small-ball expansion of Gray and Vanhecke](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6254-11511_2006_Article_BF02395060.pdf) gives \(V(l)=4\pi l^3(1-Rl^2/30+O(l^4))/3\). Differentiate in l for area and eliminate l at fixed \(V=4\pi\rho^3/3\). Smoothness holds near the positive regular settings. At fixed centre,

\[
 \left.\partial_s A\right|_V=-\frac{2\pi}{15}\rho^4\,\partial_s R+O(\rho^6).
\]

This is a leading coefficient as the ball shrinks. No finite physical radius or finite-radius error estimate is assumed. The coordinate volume density change in [the receipt](spot_counts.json) answers a different question.

| Cut | Marker, j=0 | dR/ds, separate | dR/ds, A and F together |
|---|---|---:|---:|
| 13 | upper | −.236 | +1.386 |
| 13 | lower | −5.709 | −.070 |
| 16 | upper | −1.146 | +4.930 |
| 16 | lower | −8.163 | +1.054 |

The scan covers cuts 7–19. These stops were selected after inspection. At cut 16 with j=6 the upper responses are both positive. [Interval bounds](spot_bounds.md) cover the zero-flux cut-16 signs. The earliest source response for A is cut 18 and for F cut 17, by contact order. Until then the [exact decrease in the position metric](SourceReveal.lean) on merging them,

\[
 \frac{P_A P_F}{P_A+P_F}\ d\log(P_A/P_F)\,d\log(P_A/P_F)^T,
\]

is independent of s throughout the launch neighbourhood. Even equal metric derivatives can give different curvature derivatives because the inverse metric and spatial connection enter.

## 2b · Consequence for gravity

A smaller boundary would have the right sign to balance a rising logical entropy. The same source allows opposite signs from otherwise informative instruments. Keeping [all terminal coherences](spot_echo.md) yields a third result, zero response for the normalized overlap. The [six-report construction](six_reports.md) eliminates this particular blind-bin ambiguity by retaining just the information about the source. A physical identification would also have to predict independent ranges and clock readings, select the region and stress on the same records and fix the strength without using the pull.
