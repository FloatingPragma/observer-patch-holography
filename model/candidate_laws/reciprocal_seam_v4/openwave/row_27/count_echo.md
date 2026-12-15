# Three central events can discriminate two optical geometries

**Counting all events in three causal intervals could replace the fourth
timestamp in the [clock test](conformal_echo.md).** This trades a clock
assumption for independent evidence of a common event density per proper
four-volume. The present journals do not supply this calibration.

[Predictions and journal hashes](count_echo.json) · [Calculation](count_echo.py)
· [Endpoint bounds and controls](test_count_echo.py)

## 2b · Conditional comparison

The central observer records a transmission, its prompt return with
immediate retransmission, and the second return. Match labelled receipts
at the relay and account for turnaround. From the agreed order, count
the events in the complete intervals 01, 12 and 02. The last includes
events outside the two smaller intervals. Use the same sampling rule on
all three. Require independent calibration that each count times one
common positive weight approximates its proper four-volume \(V\).
The weight cancels in

\[
 J=\frac{V_{02}^{1/4}}{V_{01}^{1/4}+V_{12}^{1/4}} .
\]

**Flat.** In units \(c=1\), the full Minkowski diamond has volume
\(\pi\tau^4/24\) for straight timelike separation \(\tau\).
The inertial centre gives \(J=1\) for any positive gaps, including the
unequal gaps in the flat causal diamond. Even three noncollinear events
on a timelike history give \(J\ge1\) by the reverse triangle inequality.
[FlatDiamondNormalization.lean](../../../../../Lean/Geometry/FlatDiamondNormalization.lean)
proves the volume formula in `timelike_diamond_volume` and a count limit
in `generated_interval_count_tendsto_volume`. The latter assumes its
specific generated events, limiting timelike tips and an unclipped
diamond. It gives no finite error for these v4 journals.

**Static de Sitter.** Let \(x,y\) be the respective central half-durations
in units of horizon length \(R\). The [radial integral](../row_26/diamond_capacity.md)
gives \(V(x)=(8\pi/3)R^4 U(x)\), where
\(U(x)=\int_0^x\tanh^3t\,dt=\log\cosh x-\tanh^2 x/2\).
With \(F=U^{1/4}\), \(J=F(x+y)/(F(x)+F(y))\).
At matched optical range \(x=y=d=\ln 2\), this is
\([U(2d)/(16U(d))]^{1/4}=0.85244222\).

Allow **each** half-trip to vary in \([l,h]=[d-.02,d+.02]\).
Substitution \(z=\tanh t\) gives
\(U(x)\le\tanh^4 x/(4\operatorname{sech}^2 x)\).
Differentiating shows \(F\) is increasing and concave. Thus
\(g=F'/F\) decreases and
\[
 \partial_x\log J\le g(2l)-g(h)/2 < .494-.603<0 .
\]
The same holds for \(y\). The two equal-endpoint cases enclose all
allowed \(J\) between .8472077 and .8577530.

With relative errors at most \(e\) on each volume, the ratio changes by
at most a factor \(((1+e)/(1-e))^{1/4}\) in either direction. No statistical
independence between counts is needed. At **15%** the static upper limit
is below .925086 and the flat lower limit exceeds .927214. At 16% the
intervals overlap. Clipping, density variation, missed events and endpoint
conventions must all fit the volume budget. The distance tolerance must
include any timing delay left in the actual intervals.

## 2a · An accidental match in observer 0's records

Use the [archived consultation order](../row_26/diamond_capacity.md) on
the shared Level 202 primary. Observer 0, offset 1597151118, counts
inclusive commits between chosen local records. The two archives at radii
2,582 and 3,000 agree on first-arrival counts in every shell through 2,582. These endpoints are untagged.

| Local records | Counts 01, 12, 02 | J |
|---|---|---:|
| 1184, 1200, 1216 | 456, 456, 3660 | .84158709 |
| 176, 1200, 2224 | 129432445, 129432445, 1038947815 | .84160373 |

Both ratios fit the hypothetical static range at 5% volume error.
Both are also within .001 of \(2^{-1/4}\), obtained simply by counting
proportionally to the **cube** of an equal-step interval length. The
earlier three-scale test excludes a single static calibration of these
commits to 5% with uniform ticks. A match therefore establishes neither
event density nor de Sitter curvature. The independent density comparison
and tagged return histories remain open.

Run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.count_echo`
from the repository root.
