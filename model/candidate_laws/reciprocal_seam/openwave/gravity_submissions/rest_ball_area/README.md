# Predicting the area around the dust source from a clock and a matter count

A central freely falling observer chooses an event and launches spatial rods perpendicular to its clock there. Their endpoints form the surface of a ball. At fixed enclosed proper volume, the ordinary and held sources predict disjoint boundary areas. The prediction uses the ordinary clock calibration and a separately counted shell stock. It is tested against the held clock and independent finite rod surveys. All readings belong to the **homogeneous spherical dust construction of Interval Echo with published records**. [Dust protocol and prior shrinking-ball proof](../../../../interval_echo_published_records/spherical_dust/PROOF.md) · [Clock and shell records](../../../../interval_echo_published_records/spherical_dust/null_beam.json) · [Independent rod survey](../../../../interval_echo_published_records/spherical_dust/results.json)

For target volume $4\pi\ell^3/3$, the table gives $(A-4\pi\ell^2)/(4\pi\ell^4)$ at $\ell=1/8$. The interval endpoints below are rounded outwards. The last column integrates the spatial rods using the clock history. The $1/8$ target is a retrospective calculation from the archived acquisitions. Actual retained rod reports use $\ell=1/512,1/2048,1/8192$.

| Preparation | From ordinary clock and this arm's count | From this arm's own clock | Independent rod calculation |
| --- | --- | --- | ---: |
| Blank | [−0.000000000001, 0] | [−0.000000000001, 0] | 0 |
| Ordinary | [−0.034401, −0.033340] | [−0.034401, −0.033340] | −0.03343410 |
| Held collar | [−0.060802, −0.057597] | [−0.060802, −0.057597] | −0.05787708 |
| Halve the collar's radial response | [−0.060802, −0.057597] | [−0.047453, −0.045468] | −0.04564214 |
| Matter counter omits the collar | [−0.034401, −0.033340] | [−0.060802, −0.057597] | −0.05787708 |

All fifteen existing rod readings at the three smaller sizes, including the two altered preparations, lie within their own clock bands. The two controls fail the independently counted source forecast at $1/8$. The forecasts, unrounded count inputs, clock hashes and bounds are in the [receipt](result.json) and [reduction](experiment.py). The [independent checker](reviewer.py) integrates the spacelike geodesic equations in comoving proper time and rejects a corrupted fourth clock observation.

## From the central clock to the ball

Use the construction's spatially flat, homogeneous interior with $a=1$ at the central mark. Its local clock and null-phase calibration obey $a(\eta)=(1-h\eta/2)^2$ and $d\tau=a\,d\eta$. Three proper-time readings at phases $-1/4,0,1/4$ then give $h=-16[\tau(-1/4)-2\tau(0)+\tau(1/4)]$ exactly before rounding. The absolute uncertainty is at most 32 clock ticks. A fourth reading at $1/2$ must agree independently. Three clocks alone would not establish this response family under arbitrary smooth continuations.

Write $s$ for proper distance along an outgoing unit spacelike geodesic launched perpendicular to the central clock, and $x$ for its comoving radius. The conserved spatial momentum is $a^2dx/ds=1$. On the collapsing branch set $a=\cos\theta$ along that rod. For $h>0$ the normalization of its spacelike tangent gives
\[
 I(\theta)=\int_0^\theta (\cos v)^{-1/2}\,dv,\quad
 x=I/h,\quad ds/d\theta=(\cos\theta)^{3/2}/h,\quad
 D=(\cos\theta)I/h .
\]
The boundary area is $4\pi D^2$ and the induced radial volume increment is $4\pi D^2 ds$. The slice follows rods normal to a single observer at a single event. A simultaneous dust-time slice would have Euclidean intrinsic geometry for all the arms. Another observer describing the same event, rod launch and rim obtains the same proper area and volume. By spatial homogeneity, any comoving observer whose entire translated ball lies in the regular interior also gets the same result at the same local scale history. A boosted observer launching rods perpendicular to their own clock defines a different ball.

Twice differentiating the displayed equations gives the exact radial equation $D''=-K D$ in proper distance, with $D(0)=0$, $D'(0)=1$ and
\[
 K=h^2\frac{3-\cos^2\theta}{2\cos^5\theta}.
\]
Suppose $0\le h_{\min}\le h\le h_{\max}$ is the measured clock interval, and put $c=1-(2h_{\max}\ell)^2/2$. The target volume is attained by $\theta=2h\ell$. Indeed, before that angle $I\ge\theta$, $D\ge c\theta/h$, and integrating the volume gives at least $(4\pi/3)(2\ell)^3c^{7/2}$ at that endpoint. On every tested ball $8c^4>1$. Also $I\le\theta/\sqrt c$, $c>(2h_{\max}\ell)^2$ and the numerator $\sqrt{\cos\theta}-\sin\theta\,I$ of $D'$ stays positive. The bound $x\le 2\ell/\sqrt c<1$ keeps the rods in the material. The zero-rate solution is the flat limit.

Consequently $h_{\min}^2\le K\le h_{\max}^2(3-c^2)/(2c^5)$. On the increasing branch $(D')^2=1-2\int_0^D K(v)v\,dv$. Thus at a given areal radius $D$ the proper volume is bracketed by the two constant-curvature integrals
\[
 4\pi\int_0^D\frac{v^2\,dv}{\sqrt{1-kv^2}}
\]
at the lower and upper $k$. Inverting at the target volume gives the area bands. The executable bounds the binomial series for each integral by a positive tail and bisects with exact fractions. This is a finite volume comparison at every listed radius. The algorithm uses no pointwise measured area or Einstein equation.

## From independently weighed matter to a new geometry

The homogeneous shell law fixes $h^2$ proportional to enclosed rest count at a fixed shell label for all preparations with common coupling. The ratio of two arms' annular counts cancels that unknown proportionality. Each stock has two counters rounded down at the same two comoving shells. Allow one count either way on their difference. Combine the ordinary clock interval with this independently measured ratio to bound the held $h$, then predict its area as above. The source forecast does not read the held clock or any held rod. A universal gravitational coupling on Reciprocal Seam would require its own response law.

## Native archive and replay

The radius-7,904 Reciprocal Seam manifest has SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Its central journal stores origin-offset changes, version changes and port/load words. Its material geometry file specifies the spherical address layout and core/halo. Neither supplies a proper crossing radius, calibrated marker density or transverse proper area for the switched 52–40 chamber. A transfer of the dust conclusion would require a derivation of its clock and shell response family for that independently weighed chamber. [Native campaign](../../../RUNS.md) · [Same-chamber clock comparisons](../../row_26/tagged_mass_response/proper_ball/README.md)

From the RER root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.rest_ball_area.experiment --verify
python3 -B model/candidate_laws/reciprocal_seam/openwave/gravity_submissions/rest_ball_area/reviewer.py
~~~
