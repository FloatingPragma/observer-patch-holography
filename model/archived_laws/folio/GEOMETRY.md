# From two counts to a test of geometry

[Measured intervals](SCORECARD.md) · [Distance calculation](distance.py) · [Conditional algebra](Radar.lean)

## What one holder measures

At an earlier payment count k let $U=1+k/144$. During the next visit a single yes has probability $1/U$. Let W be the number of words through payment and Y the number of those words whose first two answers are yes. One payment ends the visit. In the independent draw model,

$$
 E[W\mid k]=U^4,\qquad E[Y\mid k]=U^2,\qquad
 E[W\mid Y,k]=YU^2 .
$$

Indeed each word pays with probability $U^{-4}$. At each first-pair approval the remaining pair succeeds independently with probability $U^{-2}$. Waiting for the next first-pair approval also takes $U^2$ words on average. The last identity follows by summing Y such waiting times. The two counters share words.

A different reading counts first-word yeses X in one column. Put $c=145/144$. For N visits beginning at rank k, conditional on the paid routing and with the visit interval fixed independently of this column,

$$
 E[c^X]=\prod_{j=0}^{N-1}\left(1+\frac{1}{144+k+j}\right)
       =1+\frac{N}{144+k}.
$$

This motivates the local time convention $X\log c$. The hand that chooses a stopping event does not satisfy the fixed-interval hypothesis automatically. The finite clock comparison uses its actual ticks.

## A measured projection

For each window use homes 1 through 79 and tabs 5 through 9. At each tab t pool actual departures up and down one tab into $m_t^+,m_t^-$. Count destinations at home 0 as well. Sum the chosen visit cost Y, W or one into $Q_t$. Let $g_i$ be the change of a function between tabs i and $i+1$. Ask how large the change from 5 to 9 can be if the squared changes fit every row's budget. With supplied pitch $d=1/2$ the comparison is

$$
 \max_{g_i\ge0}\sum_{i=5}^8g_i,\qquad
 m_t^- g_{t-1}^2 + m_t^+ g_t^2 \le d^2 Q_t,\qquad
 g_4=g_9=0 .
$$

Every departure contributes its full cost, even at the two outer edges. Taking absolute values of the increments cannot decrease the maximum. A function of tab alone gives one projection. This comparison does not measure the separation of arbitrary points on the sphere.

**Checking all allowed alignments.** For each holder separately allow every prefix length between its forced past and the largest prefix outside the anchor's strict future. Keep nonnegative visit counts. This enlarges the allowed set. For each trial vector g, find the worst violation separately for each holder and sum within its row. A nonpositive sum in every row certifies the lower bound simultaneously.

For the upper bound weight the rows by nonnegative $\lambda_t$. The coefficient of $g_i^2$ in their sum is $a_i=\lambda_i m_i^+ + \lambda_{i+1}m_{i+1}^-$. When $0<l_i\le a_i\le h_i$,

$$
 2g_i\le a_i g_i^2+\frac{1}{a_i}
 \le a_i g_i^2+\frac{l_i+h_i-a_i}{l_i h_i}.
$$

Summing and substituting the weighted row budgets gives an upper bound additive over the holder choices. The reader computes the extrema of $a_i$ and maximizes that bound over the allowed choices. [Witnesses](bounds.json) store g and the multipliers k in units of $10^{-9}$, chosen by numerical optimization on the recorded windows. The [checker](distance.py) divides k by $10^9$ to obtain $\lambda$, verifies feasibility, derives the upper bound with rational arithmetic and rounds the endpoints outwards to thousandths. Optimality of those trial values is unnecessary for the enclosure.

## The conditional three-dimensional description

A possible local interpretation uses a regular patch away from defects. Supply planar unit directions $d_1,d_2,d_3$ at 120° and alternating tab spacing $\sqrt2\,d$. The twelve reference steps are $d(d_i-d_j,0)$ for $i\ne j$ and $d(d_i,\pm\sqrt2)$. Their equally weighted mean vanishes and their second moment is $d^2 I_3$. This reference development and its length scale are assumptions.

Before pooling or restricting to tab functions, consider a local bound $\sum_y N_{xy}(f_y-f_x)^2\le d^2\sum Z$ at each holder x. Here $N_{xy}$ counts observed sends to y and Z is the measured visit cost. Assume refinement with smooth U, windows short enough to keep U nearly constant and enough visits that both the cost averages and direction frequencies converge locally. For a smooth test function, dividing by the visit count and $d^2$ gives the limiting constraint $|\nabla f|^2\le E[Z]$. If the corresponding distance suprema converge to their intrinsic smooth limits, the Y and W line elements are $U|d\mathbf x|$ and $U^2|d\mathbf x|$. The four finite tab comparisons do not prove these refinement hypotheses or select a physical ruler.

One further assumption matters for the clock. If the local level grows by a common increment $dT$ and first-hand readings converge to $d\tau=dT/U$, one holder A can eliminate T by $T=U(0,A)(\exp(\tau_A)-1)$ from its own opening. This choice has no universal time zero. If the local increment is instead $f(\mathbf x)dT$, the corresponding rate is $f/U$. The contact count W alone cannot certify the lapse.

## Four directions

Suppose the holders are comoving, the spatial metric on the compared cuts is the Y metric $\gamma$, and calibrated return signals probe a single smooth local light cone. Write the tangent metric with a possible time-space cross term b as

$$
 ds^2=-q^2\,dT^2+2b(d\mathbf x)\,dT+\gamma(d\mathbf x,d\mathbf x),
 \qquad q>0 .
$$

To first order the two coordinate durations for opposite displacements v are $h\pm b(v)/q^2$. Setting the interval to zero gives the squared half-duration R in the emitter's proper time after removing the reflector's delay,

$$
 R(v)^2=q^2h^2=\gamma(v,v)+\frac{b(v)^2}{q^2}.
$$

Measure the ratio of squared radar length to squared W length along **three horizontal unit directions** $p,r,p-r$ with 60° between p and r, plus **one tilted unit direction** w. Units here are Y lengths. At each point the proposed W and Y forms are proportional. Equal radar ratios would therefore make

$$
 x^2,\quad y^2,\quad (x-y)^2,\quad z^2
$$

equal, with $x=b(p)/q$, $y=b(r)/q$, $z=b(w)/q$. The first three can agree only at zero. The tilted reading then forces z to vanish. Since the directions span space, $b=0$. Three independent directions alone allow a nonzero linear functional with equal projections. The [Lean check](Radar.lean) also bounds each of $x^2,y^2,z^2$ by $8e/3$ if all four squares are within e of a common value. Run it from the repository root with

~~~sh
cd Lean
lake env lean ../model/archived_laws/folio/Radar.lean
~~~

**What that would buy.** With the common increment, calibrated spatial distances and this local comparison throughout a smooth patch, the metric becomes $-dT^2/U^2+U^2\,d\mathbf x^2$. For an affine profile $U=u_0+T-\beta z$ its spatial scalar curvature is $2\beta^2/U^4$. In the stated normalization the extrinsic curvature is $\pm\gamma$, so the normal Einstein constraint gives $G_{nn}-3=\beta^2/U^4$. This calculation predicts a geometric term under the stated hypotheses. An independent source measurement, the [fixed-volume and stress premises](../../candidate_laws/REQUIREMENTS.md#gravity) and a test of freely moving matter are separate obligations.

The observed payments do not provide these calibrated round trips. The [same-tick cases](SCORECARD.md#a-clock-comparison-independent-of-the-unknown-alignment) show the problem with treating every directed path as a physical signal. A decisive test needs a signal the holders can identify, a separate measurement of the turnaround delay and a clock and range calibration shared across the four directions.
