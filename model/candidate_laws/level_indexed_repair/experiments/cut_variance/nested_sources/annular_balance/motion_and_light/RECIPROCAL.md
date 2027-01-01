# Two stations predict a clock comparison from bearings

**2a and 2b · Conditional calculation for OW-26 and OW-27.**
Observers A and B each launch a fast and a slow massive probe.
Each records the departure and arrival directions it sees.
They repeat the experiment on a second source preparation.
If each station repeats its own launch speeds, the directions
can predict the reading of B's clock relative to A's and the
arrival bearing of a light pulse. Neither station has to give
a number for a speed. The two stations can use different speeds.

On a third preparation withhold both launches from B, the light
reading and the clock comparison. A's two probes give predictions
for all four readings. The [controls](reciprocal.py) use synthetic
bearings. Applying this test to level-indexed repair requires
identified free tracks, measured directions in matched stationary
frames and evidence that each station repeats its launches.

## Which records enter?

Use the [static spherical description](TWO_SPEEDS.md) of the
records in each preparation, with light speed one. Let $R$ be
areal radius and $N$ the positive relative rate of stationary
clocks. Their normalizations can differ between preparations.
For each track measure the angle $\theta$ from the outward radial
in the local stationary frame at each end. Use nonradial tracks
with nonzero speed throughout. Record

$$
 Y=\left(\frac{\sin\theta_A}{\sin\theta_B}\right)^2
$$

for launches from A. For fresh launches from B record $Z$ with
the stations exchanged. Subscripts $f,s$ designate fast and slow.
Keep the association of endpoints and the inward or outward branch
independently. The squared sine alone loses that branch.

For one preparation put

$$
 T=(N_B/N_A)^2,\qquad S=(R_B/R_A)^2,\qquad C=S/T .
$$

For a freely moving massive probe of conserved energy per unit
mass $E$, angular momentum per unit mass is
$R\sqrt{E^2/N^2-1}\sin\theta$. At launch with local speed $v$
put $\kappa=(1-v^2)/v^2$, so $E^2/N_{\rm launch}^2=1+1/\kappa$.
Conservation gives

$$
 Y=C+\kappa_A(C-S),\qquad
 Z=C^{-1}+\kappa_B(C^{-1}-S^{-1}).
$$

For light the corresponding forward ratio is $C$ by conservation
of $R\sin\theta/N$ along a ray. Thus $C$ predicts the sine of
the arrival angle from a known light launch. To test $T$, A sends
two identified pulses on the same stationary path. The interval
on B's clock between receptions divided by the interval on A's
clock between emissions should be $\sqrt T$ in matched local
units. Stationary propagation and equal processing delays for the
two pulses matter. No comparison of clock origins enters.

## Solving for the speeds

Write $\delta_A=\kappa_{As}-\kappa_{Af}>0$ and define

$$
 p=\frac{\kappa_{Af}}{\delta_A},\quad
 P=\frac{1+\kappa_{Af}}{\delta_A}.
$$

Define $q,Q$ analogously at B. These four quantities are fixed
across preparations. In each preparation let $U=Y_s-Y_f$ and
$V=Z_s-Z_f$. If $T\ne 1$ these have opposite signs. Put
$x=Y_f/U$, $y=Z_f/V$ and $D=1/(UV)$. Then

$$
 C=U(x-p),\quad S=U(x-P),\quad
 C^{-1}=V(y-q),\quad S^{-1}=V(y-Q).
$$

In particular $x=p+(P-p)/(1-T)$. The two expressions for $D$,
$(x-p)(y-q)$ and $(x-P)(y-Q)$, give

$$
 y=b-mx,\qquad m=\frac{Q-q}{P-p}>0,\quad b=Q+mp,\qquad
 x^2+D/m=(p+P)x-pP .
$$

Two distinct $x$ values determine both lines. The slope of the
second gives the sum of the roots and its intercept gives minus
their product. Require distinct roots $0<p<P$ and
$0<q=b-mP<Q=b-mp$. This recovers
$\kappa_{Af}=p/(P-p)$ and $\kappa_{As}=(p+1)/(P-p)$, with
the same rule at B. All four speeds lie strictly between zero
and one. The ordering fixes which extrapolation gives light.

These checks suffice for the endpoint equations on positive
data with opposite gaps. If $x>0$, then $y<0$ and
$x-P=(Q-y)/m>0$. If $x<0$, then $U<0$. Either way $C,S>0$.
Substitution gives both reciprocal relations. Existence of a
connecting geodesic and the choice among multiple images need
separate checks.

Equal lapse gives $U=V=0$, $Y_f=Y_s=1/Z_f=1/Z_s$ and $C=S$.
It supplies no launch calibration. A single vanishing gap
contradicts the hypotheses. Repeated $x$ requires identical
$y,D$ and gives no second constraint. For an additional
preparation use only $Y_f,Y_s$ and the fixed roots to predict

$$
 C=Y_f-pU,\quad S=Y_f-PU,\quad T=S/C,\qquad
 V=\frac{C^{-1}-S^{-1}}{Q-q},\quad
 Z_f=C^{-1}+qV,\quad Z_s=Z_f+V .
$$

## A held comparison and a rival

| Preparation | $Y_f,Y_s$ | $Z_f,Z_s$ |
|---|---|---|
| First | $28/9,20/9$ | $19/64,11/32$ |
| Second | $27/8,9/2$ | $14/45,8/45$ |
| Held | $7/2,3$ | Predicted $11/40,3/10$ |

These give $(p,P)=(1/2,1)$ and $(q,Q)=(1/3,1)$.
On the held preparation $(C,T,S)=(15/4,16/15,4)$.
As a shape check, suppose the same preparation gives
$N^2=\alpha-\beta/R$ on a band. Then $T-1$ is proportional
to $1-1/\sqrt S$ at fixed A. At radius ratio 3 the held
pair at radius ratio 2 predicts $T=49/45$. The script tests
this on a further synthetic pair launched by A. Inferring
inverse-square free fall also requires the relation between
proper distance and areal radius, a weak-field domain and the
free-release comparison. The shape check supplies no independent
source strength or value of Newton's constant.

**Why the launches matter.** Normalize $N_A=1$ in each
preparation. Change $N^2$ to $(N^2+1)/2$ and multiply the
whole metric by $(N^2+1)/(2N^2)$. Light paths agree. Replacing
$E^2$ by $(E^2+1)/2$ multiplies the spatial metric for massive
trajectories $(E^2/N^2-1)g_{\rm spatial}$ by the constant $1/2$.
Thus even the full spatial tracks can agree. Both launch
parameters $\kappa$ at A double. At B both acquire the factor
$1+1/T$, which differs between preparations. The held clock
comparison would give $T=31/30$. Even a stable ratio of the two
$\kappa$ values at each station misses that drift. Compare each
launch against a local light transit over the same short path,
with delays bounded separately, or use an independently calibrated
local momentum standard. Withhold the interstation pulse ratio.

## Resolution

Run **python3 -IBS reciprocal.py**. The reader uses exact rational
arithmetic on the table. With each input squared sine ratio in
an interval of radius $10^{-8}$ it encloses the held $T$ between
1.066651 and 1.066682. The calculation propagates closed intervals
through both slopes, the quadratic roots and the predictions,
rounding square roots outwards. Include direction and frame errors
before forming the input intervals. Bound launch drift separately
or return to the original equations with independent speed ranges.
If a required denominator or the root separation can vanish, this
calibration is unresolved. Close lapse ratios and bearings near
the radial direction can make the required precision severe.
