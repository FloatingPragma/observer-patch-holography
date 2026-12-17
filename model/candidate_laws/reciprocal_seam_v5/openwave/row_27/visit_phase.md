# How far does a local exchange clock advance?

**2a · A phase comparison at four links.** Changing the source changes
what the receivers see. At the third HY visit the difference in signed
position between high and low loading is +.01442. Redistributing the
same total changes the TH reading by +.00536. Yet the advance recovered
from positions on either side of each visit is **a quarter turn** in
all 16 cases. The receivers can isolate that phase even with unknown
detector gains. A position mark breaks the inference in a detectable way.

**2b · A conditional exterior test.** If these phases tracked proper
intervals between matched marks with stable gains, three ordered
exterior links would rule out a change in either the compact mass or
uniform term of the [static spherical model](three_clocks.md). This
implication needs no numerical radius assignments. The experiment
measures active phase. It leaves idle time and the conversion to
proper duration undetermined.

## What the two homes record

Use the [ten-home station](../../research/holography/common/settled/stationprobe/README.md)
on v5 Level 202 World fork 204, job `20261216-v5-r13952-02`, shot 0.
The [counts](visit_phase.json) give manifest and extract hashes.
Add 1600534000 to C,U,T,H,Y = 731,729,550,556,559. All
[28 views](probe_geometry.md) put them in that order on a ray.
The archive fixes the homes, contacts and stock. These are simulated
follow-ups with supplied preparation, isolation and detectors.

Use the [same loading and transfer](material_rate.md) at both signs
of $1/16$. The source lottery is hidden from the detector. With the
centre and plus programs equally likely, activation probabilities
are $(1/2+s,1/2+s)$ or $(1/2+s,1/2-s)$ respectively. Delivery plus
the two exposures costs $12+14s$ or 12 in units of $\pi/4$ above
the electric term. This price excludes interrogation. Vary just the
second neutral, starting at H. Give it $k$ preparatory HY visits,
then release the complete tree. Each link counts its own appointments
from release. Keep every start after stock and encoding succeed.

At CU, UT, TH and HY ask on **fresh copies** just before or just after
the specified layer. Record +1 for left only, −1 for right only and
zero otherwise. Ask directly and on a separate copy after one extra
isolated visit of that link. Each side of the appointment thus gives a
two-component mean. No earlier observations occur during release.
The counts store the two nonzero totals for each question, with the
remainder scored zero.

## A calibration that can fail

Write $Z$ for the direct mean. In the one-neutral block of the link let
$Y=2\operatorname{Im}\sum_b\overline{v_{Lb}}v_{Rb}$, summing over
the other neutral's position and averaging over the lottery. A visit
with odd versus even phase $e^{-i\theta}$ rotates $(Z,Y)$ by $\theta$.
This follows by applying $\cos(\theta/2)I+i\sin(\theta/2)S$ with
$S$ the swap. Equal occupancies score zero, disjoint visits commute
and the electric phase $7/108$ is common. Correlations with the rest
of the tree can change the input but do not affect this identity.
The [registered visit](../../SPEC.md#release-and-detection) has
$\theta=\pi/2$, so the measured coordinates are $(Z,-Y)$.

To infer the angle **without inserting that value**, allow the
two readings to be any fixed nonsingular linear map $B$ of $(Z,Y)$,
with separate constant offsets before and after. At appointment
three let $x_k,y_k$ denote the pre and post pairs. Use
$$
 X=[x_0-x_3,\ x_2-x_3],\qquad W=[y_0-y_3,\ y_2-y_3],\qquad
 F=WX^{-1}=B R(\theta)B^{-1}.
$$
Then $\det F=1$ and $\operatorname{tr} F/2=\cos\theta$.
Use the branch $0<\theta<\pi$. A complete extra turn is invisible.
The rule assumes one transfer over these settings. A changing
output calibration can mimic a different rotation exactly.

The [integer replay](test_visit_phase.py) gives $\sigma_{\min}(X)>.06138$
in all 16 cases. At the first two CU appointments the pilot can
influence the pre-reading at most through the initial H population.
Only TH can bring it to that part of the tree, and the first HY
comparison after TH cannot feed the second CU input. The four launch
choices then give at most one independent difference. One difference
cannot identify a general conjugated rotation. For independent pre
and post differences $x,y$, the matrix with columns $x$ and
$(y-x\cos\theta)/\sin\theta$ works at every allowed angle.

* Reserve the original $k=1$ probe. At appointment three this checks
  the complementary mixtures, since opposite pairs sum to the same
  input. At appointment **four**, forecast the post reading from
  its measured pre reading as $y_3+F(x-x_3)$ using the earlier
  calibration, testing stability across visits.
* Doubling the terminal visit gives $F=-I$. Copying the left position
  just before the visit and retaining both outcomes gives
  $F=\left(\begin{smallmatrix}0&0\\-1&0\end{smallmatrix}\right)$.
  It passes the quarter-turn trace test but has zero determinant.

## Resolution and independent detector

The [replay](visit_phase.py) draws grouped counts for $2^{32}$
accepted starts per question. Over 320 signed means the simultaneous
Hoeffding radius $e=\sqrt{2\log(640/10^{-6})/2^{32}}<.000098$
has failure probability at most $10^{-6}$ for independent starts.
Each of the opening contrasts uses $k=1$ and costs at most $2e$.
Across the saved banks the determinant differs from one by less than
.00052 and the largest held error in Euclidean norm is below .000095.

In operator norm both empirical difference matrices miss by at most
$4e$. Hence
$$
 \|\widehat F-F\|\le
 d=\frac{4e(1+\|\widehat F\|)}{\sigma_{\min}(\widehat X)-4e}.
$$
Half the trace costs at most $d$, giving
$|\theta-\pi/2|<.013$ radians in every bank under the transfer
hypothesis. The held discrepancy allowance is
$d\|\widehat x-\widehat x_3\|+2\sqrt2 e(1+\|\widehat F\|+d)$.
The bounds cover sampling, with no allowance for analyzer drift.

**Match the appointment, too.** The [angular experiment](../row_26/RAY_PLAN.md)
prepares the same $+Y$ pilot as $k=1$. It reads signed axes on
independent copies at the **end of list four**. Our post reading
stops immediately after the fourth visit of the chosen link. Convert
our second component to $Y$ by negating it. At HY the remaining
XZ and AC contacts commute with both readings. Across all four
source settings the eight $Z,Y$ means in the [angular counts](../row_26/ray_transport.json)
differ from ours by less than .000034 and from the earlier calibration's
forecasts by less than .000067. At UT the intervening CU and TH visits
matter. Each of the eight direct differences exceeds .150 in magnitude.
The [cross-check](test_visit_ray.py) allows .000278 for direct
comparisons including both instruments, with combined failure
probability at most $2\cdot10^{-6}$. It checks the identification
of the signed readings on this launch, without identifying a light ray.

## What three such clocks would imply

Suppose each source bank $s$ has one stationary exterior with
positive lapse $N_s(r)=\sqrt{1-2m_s/r-L_sr^2}$. Grant that each
of three links reads
$$
 \theta_{is}=g_i T_s\int N_s(r)\,d\nu_i(r).
$$
Here $T_s$ is a common separation of reference marks in static time.
The unknown positive $g_i$ includes the oscillator frequency per
proper time and its active fraction, fixed across banks. The fixed
positive measures can describe three distinct point radii or extended
links in ordered radial intervals with disjoint interiors and positive
weight in each interior.

If the three phase ratios between banks are equal, $N_+-cN_-$
averages to zero on all three for the same $c>0$. Continuity gives
three distinct positive zeros. Squaring there gives
$$
 (1-c^2)-2(m_+-c^2m_-)/r-(L_+-c^2L_-)r^2=0.
$$
A nonconstant left side has at most one positive critical point.
Thus $c=1$ and both coefficients agree across the banks. This applies
to exact model predictions. Two stations can miss a change, as in the
[three-clock example](three_clocks.md).

At finite resolution, the ratio of two links' relative advances
$(\theta_{i+}/\theta_{i-})/(\theta_{j+}/\theta_{j-})$ is bounded above
by $[(\pi/2+.013)/(\pi/2-.013)]^2<1.034$ in either order.
The unknown $g_i,g_j,T_+,T_-$ cancel. There is no uniform mass
bound without separation information. For example
$N_-=1$, $N_+=\sqrt{1-2/r}$ and $T_+/T_-=\sqrt2$ give phase ratios
arbitrarily close to unity on three distinct bands near $r=4$.

The ordered homes do not certify such exterior intervals. U and T
participate in delivery. A different lapse for each hidden launch
would also require a model of the resulting mixture. A change in the
fraction spent on active exchange can hide a lapse change. Common
marks, an independent duration standard, source identification and
a light-path comparison remain necessary for a gravitational reading.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.visit_phase"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_visit_phase" "$p.test_visit_ray"
~~~
