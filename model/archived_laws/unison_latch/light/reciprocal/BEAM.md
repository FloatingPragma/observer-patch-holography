# How much should light focus around observer 8?

**A conditional prediction survives every smooth interpolation of
six angular averages with the stated time response.** Take the
[measured opening comparisons](SKY_FLUX.md) as a distributed
Maxwell detector. Supply a positive linearized null response.
Then the observer's past light cone has a minimum area deficit
at a fixed affine distance. Two explicit fields reproduce the
same measurements and predict different deficits. One attains
the minimum.

[Fields and beam calculation](beam.py) · [Predictions](beam.json) ·
[Independent quadratures](test_sky_flux.py) · [Finite bounds](Beam.lean) ·
[Quantum interpretation](VACUUM.md) · [Joint bound for both areas](APERTURE.md)

## 2a · Which instrument does the observer need?

Work in a proposed 3+1D chart about 8. Set light speed and one
active clock interval to one. Give a measurement a symmetric
time window of half-width $L$, ending at its clock mark. Take
$L=1/4$ in the example. Reset the time coordinate for each
formula to put the middle of its window at zero. The observer
is at $x=0$. Assign neither individual homes nor offers spatial
positions in this ball.

For a smooth transverse profile $e(v,s)$ at unit bearing $v$,
use the [sky theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1554)
with normalized angular mean,

$$
 X(t,x)=(E,B)(t,x)=\langle(e,v\times e)(v,t-v\cdot x)\rangle_v.
$$

Each summand solves the free Maxwell equations. Use the
[gradient and circulation dipoles](../../../unison_loom/MAXWELL.md#step-3--a-field-about-the-observer)
of this profile. The proposed interpretation of the opening
means $m=(p,b)$ is that, in field units with common gain $a>0$,

$$
 M=a\sqrt{2/3}\,(p,-b)=\int_{-L}^L k(s)X(s,0)\,ds,\qquad
 k(s)=\frac{15}{16L}(1-s^2/L^2)^2.
$$

The angular factor follows from $\langle vv^t\rangle=I/3$.
No higher angular mode changes this central reading. The gain,
wave interpretation and exposure are hypotheses. An instantaneous
reading does not give the bound below.

For the flat ball put $W=(L^2-r^2)/(2L)$ and
$C=\int_B W\,d^3x=4\pi L^4/15$. Slicing perpendicular to any $v$
through $v\cdot x=s$ gives a disk of integrated weight
$\pi(L^2-s^2)^2/(4L)=Ck(s)$. Hence

$$ M=C^{-1}\int_B W X(0,x)\,d^3x. $$

This derives the aperture needed for this particular comparison.
It is a distributed linear measurement. The
[point-sample counterexample](READOUT_COMPLETENESS.md) still
applies to detectors with a different response.

For ordinary Maxwell energy $\rho=(|E|^2+|B|^2)/2$ the weighted
energy $K$ obeys

$$
 K=\int_B W\rho=\frac C2|M|^2+
 \frac12\int_B W|X-M|^2\ \ge\ \frac{Ca^2}{3}|m|^2.
$$

Invisible waves can change the excess above this floor. The
[weighted finite version](LatchFlux.lean) uses one shared energy
budget for all components. With a regular weak perturbation of
the flat reference, fixed vacuum term and $G'_{00}=g\rho$ on
this slice, the [fixed-volume area identity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2602)
gives $-A'|_V=gK$. A prime means derivative at zero perturbation.
This predicts a smaller rim at equal volume. At equal area the
volume derivative would be $gLK/2$.

## A comparison on one past light cone

Use signature $(-+++)$. At the vertex $(L,0)$ choose the
observer's rest tetrad. Label a sky direction by $n$ and normalize
the past affine tangent by its unit frequency there. In the
reference chart the ray is $(L-r,rn)$ with tangent $-k_n$,
$k_n=(1,-n)$. This comparison fixes the affine endpoint $L$,
not a redshift or radar time. It requires an independent optical
calibration and a regular cone up to that endpoint. Define

$$
 R_n X=(I-nn^t)E-n\times B,\qquad T_{k_nk_n}=|R_n X|^2 .
$$

Let $D$ be minus the derivative of the total area of this cut.
Assume only $R'_{ab}k_n^ak_n^b=g T_{k_nk_n}$ for its null Ricci
response, with $g>0$. The reference area distance is $r$. Its
first variation has second derivative $-r g T_{k_nk_n}/2$ and
zero initial data by the [optical equation](../../../unison_spindle/FOCUSING.md#from-the-source-to-the-area-derivative).
Shear enters quadratically about the flat cone. Thus

$$
 D/g=\int d\Omega\int_0^L A(r)|R_n X|^2dr,\qquad A(r)=Lr(L-r).
$$

This formula needs the flux on the observer's cone. The weighted
energy at the middle of the window supplies a different moment
of exactly that flux. Use the diamond conformal Killing vector

$$
 \zeta=\frac{L^2-t^2-r^2}{2L}\partial_t-\frac{t}{L}x^i\partial_i .
$$

Conservation and zero trace of Maxwell stress give zero divergence
of $-T^{ab}\zeta_b$. At $t=0$ the time component is $W\rho$.
On $t=L-r$ the vector $\zeta$ is $r(L-r)k_n/L$. Integrating over
the upper half of the diamond with outward coordinate covector
$(1,n)$ gives

$$
 K=\int d\Omega\int_0^L w(r)|R_n X|^2dr,\qquad
 w(r)=r^3(L-r)/L.
$$

This is the flat conformal energy used in
[Jacobson and Visser's diamond comparison](https://arxiv.org/abs/1812.01596).
In particular the cone and spatial area derivatives need not agree.

### Sharp lower bound from the averages

Polarize the energy identity against the constant Maxwell solution
$Y=M$. The mixed term is $C|M|^2/2$. Cauchy–Schwarz on the cone gives

$$
 (C|M|^2/2)^2\le (D/g)\int d\Omega\int_0^L
          \frac{w^2}{A}|R_n M|^2 dr .
$$

The angular integral of $|R_n M|^2$ is $8\pi|M|^2/3$.
The radial factor integrates to $L^4/42$. The second factor is
therefore $5C|M|^2/21$. Including zero signal by continuity,

$$
 \boxed{D\ge(21/20)gC|M|^2=(7/10)gCa^2 |m|^2.}
$$

The [Lean proof](Beam.lean) checks the algebra given the mixed
reading and column norm. The continuum identities and the
identification of source and clocks are separate arguments.
The [per-history bounds](SKY_FLUX.md#what-each-observer-can-resolve)
sum different sky comparisons. The sum does not describe one
accumulating deficit at the last mark.

Even a fixed angular direction gives a constraint on the spatial
slice. For unit $u$ sum the stress contractions for $(1,\pm u)$.
The cross terms cancel, leaving twice the squared transverse
electric and magnetic fields. For the same frame across readings,
write $P=\sum_j p_jp_j^t$. The sum over cuts of the weighted
opposing contractions divided by $Ca^2$ is at least
$4(\operatorname{tr}P-\lambda_{\max}P)/3$ for every $u$.
This is positive on every history, using the load formula for
$p_j$. This spatial average alone would not imply focusing
on an individual ray.

## Two continuations and a control

For each exposure take a constant six-vector $M=(M_E,M_B)$.
One solution has $X=M$ throughout the diamond. Another has
electric field

$$
 E(t,x)=\left(\frac23\tau^2+\frac4{15}|x|^2\right)e_0
       -\frac2{15}(e_0\cdot x)x+\frac23\tau x\times b_0 ,
 \quad \tau=t-L,\qquad (e_0,b_0)=\frac{21}{16L^2}M .
$$

Obtain $B$ by replacing $(e_0,b_0)$ with $(b_0,-e_0)$.
Both follow from the transverse profile
$\tfrac32[(I-vv^t)M_E-v\times M_B]$ multiplied by 1 or by
$7(s-L)^2/(8L^2)$. On the interval $[-L,L]$ both multipliers
average to one against $k$. The phase intervals around successive
marks are disjoint. Extend each profile smoothly in the gaps,
for instance with cutoffs equal to one on the interval and
zero outside a slightly larger disjoint interval. Their sum
gives a single free Maxwell solution on the finite history.
This is a driven interpolation of the predicted means. It
assigns no independent motion to the source of the drive.

On the past cone the quadratic solution satisfies
$R_n X=(21/10)(r/L)^2R_n M$. This is equality in the mixed
bound. The two predictions in units $gC|M|^2$ are

| Profile | Fixed-volume deficit | Affine sky deficit |
| --- | ---: | ---: |
| Constant | 1/2 | 5/3 |
| Quadratic | 49/80 | 21/20 |

In the example field units $a=1$, [the readout](beam.json) gives
the predicted total per write and the directional sums at the
three axes and their opposites, divided by $gC$. The six axes
integrate the degree-two sky pattern exactly for these examples.
On 919 they predict 427.12 and 269.08 for the summed sky losses.
The table exhibits different gravity predictions at identical
measured means. Each minimum is sharp separately.

As a control, replace the exposure by a point sample at the
middle of the window. Multiply the first transverse profile by a
bounded smooth bump with value one at zero and support shrinking
to zero. The centre value is unchanged. On almost every ray point
the contributing set of bearings tends to measure zero. Bounded
convergence sends the sky loss to zero. A measured exposure or a
physical bandwidth restriction is essential.

## Does a weak metric exist for this source?

On any finite neighbourhood containing the observations, treat
$X$ as the zeroth-order Maxwell field. A local solution of the
linearized Einstein equation can be constructed without prescribing
the measured area. In harmonic gauge solve
$\Box\bar h_{\mu\nu}=-2g T_{\mu\nu}$ for the trace-reversed
perturbation. At a reference time take spatial components and
their time derivatives zero. Solve
$\Delta\bar h_{0\nu}=-2gT_{0\nu}$ on a larger initial ball and set
$\partial_t\bar h_{0\nu}=\partial_i\bar h_{i\nu}$ there.
The divergence and its time derivative vanish initially.
Conservation makes the divergence solve the homogeneous wave
equation, so the gauge persists in the domain of dependence.
This supplies a first variation of a regular metric for either
source. It leaves gravitational initial-data freedom. It does not
solve the nonlinear coupled system or calibrate its coupling.

**What remains open.** This comparison uses a supplied aperture,
stress and gravitational response. The receiver has no measured
beam area at an independently known affine distance here. An
independent source-to-optics implication on Latch would also
suffice. The [OPH entropy route](VACUUM.md) still needs the
physical algebra, its entropy variation and the matched area
response. Neither expansion nor the particle content follows
from the choice of a light cone.
