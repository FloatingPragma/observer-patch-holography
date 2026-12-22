# Four stations, echoes and an independent sky

**2a · Observer measurements.** A static observer can distinguish
the de Sitter echo geometry from that of inertial stations in flat
space without knowing any clock offset or tick size. Flat space also
admits *accelerated* stationary observers with precisely the same
optical geometry. To distinguish those, four stations with independent
bearings and calibrated relative clock standards suffice under the
assumptions below. Unknown independent gains defeat the second test.

**2b · Agreement.** The [eight Loom settlements](manifest.json) allow
a check of one proposed distance, which fails. The positive survey
below is a conditional prediction. No light or clock hardware was
added to the law.

[Finite arithmetic in Lean](RangeGeometry.lean) · [Journal paths](JOURNAL_RANGE.md)
· [Spatial response chart](CARRIER.md) · [Clock comparison](HAND_CLOCK.md)

## An exact check on the received packets

Use only the [previous-prefix references](../../archived_laws/unison/versions.py)
during active repair. Each edge of this dependency relation advances
one receiving write. For an origin packet at local write 1, trace the
first prefix containing it at a second named home and the first prefix
at the origin containing that version of the second home. The latter
is a round trip **through that home**, even when the origin already
knows its own packet by a shorter route. This is a statement about
ancestry. No reply selected a fresh signal. See the separate
[journal analysis](JOURNAL_RANGE.md).

I checked both receivers' receipts against the manifest. For home 0
the three neighbours are 16, 3, 4 on L1 and 64, 3, 16 on L2. None
are mutually adjacent. Their first returns take two active writes
from 0 and four between neighbours. All eight histories have at least
six writes. Origins 0 and 79 or 319 can reconstruct this from their
shared packets. From the repository root the independent layout check is

~~~sh
python3 -B - <<'PY'
import json
from model.candidate_laws.unison_loom.law import HERE, receive
for name, panel in json.loads((HERE/'manifest.json').read_text()).items():
    info, _, _, receipts = receive(HERE/'records'/name)
    assert receipts == panel['receipts']
    links = info['neighbors']
    star = links[0]
    assert len(set(star)) == 3
    assert all(0 in links[j] and not set(star).intersection(links[j]) for j in star)
    print(name, star, info['passes'])
PY
~~~

Even giving *each* clock an arbitrary increasing affine recalibration,
the reciprocal ratios below give optical sides proportional to
\((1,1,2)\) in every triangle through 0. Direct rays in Euclidean
or hyperbolic space would then require the three neighbour bearings
at 0 to be pairwise opposite. For unit bearings with cosines
\(a,b,c\), their sum has squared length \(3+2(a+b+c)\ge0\).
Thus the contradiction persists whenever all three inferred
\((1-\cos\alpha)/2>3/4\) on the admitted model and error intervals
(Lean **star_obstruction**). This excludes the exact identification
of these prefix lengths with direct optical distances. Routed paths,
clock drift, a finite propagation delay at a relay, or an emergent
long-distance field velocity need their own comparisons.

## A survey that can succeed or fail

Use four stationary stations \(0,1,2,3\) in one geodesically convex
static region with reciprocal direct rays. Record emission, immediate
return and detection of distinguishable signals in both directions.
Measure the three angles at 0 from an independent direction detector
on the same rays. Echoes inferred from the fitted bearings, or angles
assigned from a layout or the fitted echo distances, cannot test this.
Repeat at several epochs to test constant rates, stationarity and
unique path identification. The [screen paper](../../../paper/screen_microphysics_and_observer_synchronization.tex),
**prop:clocks**, and [ClockComparison.lean](../../../Lean/Time/ClockComparison.lean)
explain the separate affine test on three shared events. A send and
its reception are different events.

Let \(t_{ij}>0\) be **half** the corrected round trip on clock i.
An additive clock offset cancels. If a relay deliberately dwells for
one and two equal intervals, \(2t^{(1)}-t^{(2)}\) removes that dwell
under stationarity. Additional fixed delays require independent bounds.
Write \(t_{ij}=g_i D_{ij}\), with \(D_{ij}=D_{ji}\) the optical distance
in common travel-time units and \(g_i>0\) unknown. In station 0 ticks set

\[
 d_i=t_{0i},\qquad d_{ij}=d_i\,t_{ij}/t_{i0}
              \stackrel{?}{=} d_j\,t_{ji}/t_{j0}.
\]

Each expression equals \(g_0D_{ij}\) under the hypothesis
(Lean **common_unit**). Reserve the reverse direction to check this.
Absolute scale is still unknown.

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
**thm:fisher-static-patch**, **prop:cap-echo** and “A sky from echoes”,
gives the static optical metric. Write the radius as R, set light
speed to one and substitute \(r/R=\tanh\chi\) for areal radius r.
Dividing by the squared lapse \(N^2=\mathrm{sech}^2\chi\) leaves
\(-dt^2+R^2(d\chi^2+\sinh^2\chi\,d\Omega^2)\). Angles are unchanged.
Let \(k=1/(g_0R)\) in the central static time convention, so \(kd_i\)
is dimensionless. More generally k is the inverse optical radius in
clock 0 ticks. Put \(a=(d_{ij}+d_i-d_j)/2,\ b=(d_{ij}-d_i+d_j)/2\).
The hyperbolic cosine rule, after subtracting
\(\cosh(k(d_i-d_j))\), gives

\[
 s_{ij}=\sin^2(\alpha_{ij}/2)=S_{ij}(k)
 =\frac{\sinh(ka)}{\sinh(kd_i)}
  \frac{\sinh(kb)}{\sinh(kd_j)},\qquad
 S_{ij}(0)=\frac{ab}{d_i d_j}.
\]

The zero argument is the inertial Euclidean prediction. For strict
triangles \(0<a<d_i,\ 0<b<d_j\). Each ratio decreases strictly
with k because \(x\coth x\) increases for \(x>0\)
(\(\sinh x\cosh x>x\)). Hence \(0<s_{12}<S_{12}(0)\) determines
exactly one positive k. Use 12 only to determine it. Predict the
independent angles 13 and 23 or, withholding their side lengths, use

\[
 d_{ij}=\frac2k\operatorname{asinh}
  \sqrt{\sinh^2(k(d_i-d_j)/2)+s_{ij}\sinh(kd_i)\sinh(kd_j)} .
\]

**Finite precision.** Propagate simultaneous intervals for each
positive t by interval arithmetic, including latency. For the lower
bound \(S_-\) combine the lower endpoints of a,b with the upper
endpoints of \(d_i,d_j\), and reverse for \(S_+\). Require strict
triangles even at these endpoints for the monotonicity test. A flat
inertial survey fails if \(s^+<S_-(0)\). Keep only k with
\(S_-(k)\le s^+\) and \(S_+(k)\ge s^-\) on 12. Find endpoints by
monotone bracketing. At a held pair compare its angle interval with
\([S_-(k_{\max}),S_+(k_{\min})]\). A disjoint result rejects the
common optical radius. Overlap is a necessary check. Joint feasibility
still requires one choice of all the shared inputs.

## Why curvature of the optical metric alone is insufficient

For a static metric \(-N^2dt^2+h\), direct rays and angles measure
\(h/N^2\). In a simply connected flat static patch with ordinary
spatial coordinates the spatial Riemann tensor of h vanishes and
the time-space curvature is \(N\nabla^h_i\nabla^h_j N=0\).
Thus N is affine in Cartesian coordinates of h. A constant gives
the inertial case. Otherwise translate and rotate so \(N=\rho/R\)
on \(\rho>0\). This is the flat Rindler metric, whose optical part
is \(R^2(d\rho^2+dX^2+dY^2)/\rho^2\), exactly hyperbolic again.

Let \(f_i\) be the ticks of clock i per unit of local proper time.
All echo gains are \(g_i=f_iN_i\). For any alternate positive lapse
\(\widetilde N_i\), take \(\widetilde f_i=f_iN_i/\widetilde N_i\)
(Lean **alias_gain**). All paths and bearings in the same optical
space remain indistinguishable even with unlimited repetitions.
Affine clock comparisons measure ratios of g. To proceed, identify
the ratios \(f_i/f_0\) independently, e.g. by demonstrably equivalent
transported frequency standards. A common multiplicative uncertainty
in all the f cancels.

## A four-station test of the physical clock

At 0 put \(G_{ij}=\cos\alpha_{ij}\) for the measured unit bearings
\(n_i\), \(G_{ii}=1\). Require a positive definite G. For a common
positive k form

\[
 C_i=\cosh(kd_i),\quad S_i=\sinh(kd_i),\quad
 L_i=\frac{f_i}{f_0}\frac{t_{0i}}{t_{i0}}=\frac{N_0}{N_i},\qquad
 y_i=(L_i-C_i)/S_i.
\]

Use the unit optical hyperboloid with 0 at its origin. Each relay is
\((C_i,S_i n_i)\). The two hypotheses predict

\[
 L_i=C_i+S_i\,\boldsymbol b\cdot n_i,\qquad
 \mathcal B=y^{\mathsf T}G^{-1}y=|\boldsymbol b|^2.
\]

* In static de Sitter, the inverse lapse is the hyperboloid time
  component in the frame centred on the static pole. Changing origin
  gives a timelike linear functional. Dividing by its value at 0
  gives \((1,\boldsymbol b)\) with \(\mathcal B<1\). Conversely any
  such vector, normalized by \(\sqrt{1-\mathcal B}\), specifies a pole.
  If 0 itself is the pole the stronger prediction is \(y=0\).
* In Rindler, translate the transverse coordinates of 0 to zero.
  The time component is
  \(C=(\rho^2+\rho_0^2+X^2+Y^2)/(2\rho\rho_0)\).
  A spatial component is \(Z=C-\rho_0/\rho\), with the others
  \(X/\rho,Y/\rho\). Thus \(L=C-Z\), giving \(\mathcal B=1\).
  Rotating the half-space chart realizes every unit vector.

The three directions span space, hence writing \(\boldsymbol b\)
in their basis with coefficients u gives \(y=Gu\).
Lean **gram_identity** and **strict_gap** prove the comparison
\(y^\mathsf T\operatorname{adj}(G)y<\det G\) without dividing by a
small determinant. With only two directions, any de Sitter vector
projects to length less than one in their plane and can be extended
along its normal to a unit vector. All those data fit flat Rindler
(Lean **complete_normal**). Four stations are minimal for this
particular test in three spatial dimensions. A fifth has a further
held prediction \(L_4=C_4+S_4\,G_{4A}G^{-1}y\), \(A=(1,2,3)\).

**Error margin.** Bound all off-diagonal absolute cosines by
\(\delta<1/2\) and all \(|y_i|\) by \(\epsilon_i\), across the joint
calibration box including k. Then \(G\succeq(1-2\delta)I\).
If \(\sum\epsilon_i^2<1-2\delta\), no flat accelerated fit is possible
(Lean **flat_floor**). For an instrument check, take a synthetic
centred survey with \(k=1,\ d_i=\log2,\ G=I\). Then
\(d_{ij}=\operatorname{acosh}(25/16)\approx1.01635\), against
\(\sqrt2\log2\approx0.98026\) for inertial flat. With \(L_i=C_i=5/4\)
and \(S_i=3/4\), interval errors at most \(1/16\) on each L,C,S and
off-diagonal cosine give \(\sum\epsilon_i^2\le12/121<7/8\).
This margin addresses the accelerated alternative once the optical
test excludes zero curvature.

The comparison separates specified static families at the sampled
events. Other Weyl factors can agree there and differ elsewhere.
The paper's **thm:three-surveys** and
[Overlap.lean](../../archived_laws/unison/proofs/common/settled/scopes/Overlap.lean)
require round rulers on overlapping moving surveys. Neither that
input nor independently calibrated proper clocks follows from
the [loop detector](LAPSE.md), [written ticks](TICK.md) or the
rank of a spatial response. An actual positive Loom test still
needs a resolved direct signal, independent bearings and a comparison
that fixes relative local clock standards on those same events.

~~~sh
cd Lean
lake env lean ../model/candidate_laws/unison_loom/RangeGeometry.lean
~~~
