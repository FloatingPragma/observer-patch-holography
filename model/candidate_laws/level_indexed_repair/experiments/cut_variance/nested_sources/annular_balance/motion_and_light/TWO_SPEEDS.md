# Two speeds separate the spatial turn from gravity on clocks

**2a and 2b · Conditional observer comparison.** Send freely moving
probes at two speeds between neighbouring observers on one ring.
The measured bearings predict the [spatial turn](RINGS.md), the
initial fall of a resting probe and the bearing at a third speed.
With radar ranges from observer 0 they also predict a ratio of
stationary clocks. The calculation needs no transported gyroscope
or redshift input.

## A local angle

Use a static spherical description of the records, in units with
light speed one. Write its interval as
$-N^2dt^2+ds^2+R^2d\Omega^2$ with proper radial distance $s$,
areal radius $R$, and $N>0$ normalized at observer 0 at the centre.
The time label parametrizes the stationary comparison. Each station
uses its own clock. Primes denote derivatives with respect to $s$.
Define

$$ h=1-R',\qquad A=R(\log N)'. $$

Follow a regular equatorial polygon in increasing azimuth,
enclosing the centre once. At each vertex measure the signed
turn from the incoming forward direction to the outgoing one in
the same stationary frame. Use direct, symmetric arcs joining
successive vertices, with equal **local** speed at the vertices.
Let $H_v$ be the limit of one minus the sum of the turns divided
by $2\pi$, for speed $v$. In flat space this is zero.

To derive the limit, let $E=N^2dt/d\tau$ be the conserved energy
per unit mass along one timelike geodesic. Its proper spatial
speed per unit probe time is $J=\sqrt{E^2/N^2-1}$, and local
$v^2=1-N^2/E^2$. Angular momentum conservation keeps
$RJ\sin\theta$ constant for angle $\theta$ from the outward
radial to the forward direction. With $d\eta=ds/R$ we have
$d\eta/d\phi=\cot\theta$. Differentiating on each half arc
and continuing to the midpoint gives

$$
 -\frac{d\theta}{d\phi}=P=\frac{d\log(RJ)}{d\eta}
 =R'-A/v^2,\qquad H_v=h+A/v^2 .
$$

By reflection, the outgoing angle at each vertex equals the launch
angle at the preceding one. The exterior turn therefore equals
the integral of $P$ along one arc in azimuth. The speed can vary
along it. For light replace $J$ by $E/N$ and set $v=1$.

## What another station can predict

For slow and fast **squared** speeds $u<w$ and readings $S,F$,

$$
 h=\frac{wF-uS}{w-u},\qquad A=\frac{uw(S-F)}{w-u}.
$$

Only the speed ratio enters $h$. Determine speeds independently,
for instance by comparing local crossings over the same short
baseline with a light pulse. The predicted held light deficit is
$h+A$. At release from rest the radial geodesic equation gives
$d^2s/d\tau^2=-A/R$, so positive $A$ means inward fall. Neither
a pressure assumption nor equality of the two responses enters.
On the additional static spherical Einstein branch with no
cosmological term the radial equation in geometrized units gives
$A(1-h)=h-h^2/2+4\pi R^2p_r$ with radial pressure $p_r$.
For a Schwarzschild vacuum with central mass length $m$ and no
cosmological term the predictions are
$R(h-h^2/2)=m$ and $A=m/[R(1-h)]$. The angular comparison alone
cannot establish the source normalization or an unfitted coupling.

Set $\chi$ equal to half the prompt radial return on 0's clock.
Then $d\chi=ds/N$. For $C=R/N$,

$$
 C(0)=0,\quad dC/d\chi=1-h-A,\qquad
 \log\frac{N(b)}{N(a)}=\int_a^b \frac{A}{C}\,d\chi .
$$

Here $a,b$ label two noncentral stations by radar distance.
Opposite prompt round trips between the same stationary stations
must have local duration ratio $T_b/T_a=N(b)/N(a)$ after local
unit calibration. A common change of scale cancels. Recover $C$
from the centre or supply an independent boundary value. At first
order around flat space one may use $C=\chi$ in the integral,
so only the surveyed band is needed. Apply the same approximation
to insert the measured **change** of $h$ in the [area comparison](RINGS.md).
On opening 1500 with backgrounds 7 and 5 this would test the
[opposite survey signs](CHORDS.md) without fitting an area gain.

## One observer can estimate both speeds

Use the [optical comparison](../../../../../openRSI/switch/RING.md)
on the same vertices. For each massive pulse compare the light
and massive round trips on the same clock at one endpoint. Remove
the two turnaround durations independently, match the local launch
energy at the two ends of each symmetric trip and require reversible
branches. In the optical length element $dl$, the two one-way
durations are proportional to the optical length $L$ of the light
path and $\int_{\rm massive} dl/v$, with the same endpoint factor.

Suppose the light path minimizes optical length and the massive
path minimizes its fixed-energy length in the same small region.
The latter length is $\int J\,ds_{\rm spatial}=E\int v\,dl$.
With $0<l\le v\le b$ on both paths and massive optical length
$B$, comparing these functionals gives $L\le B\le b L/l$.
Consequently the observed round-trip ratio satisfies

$$
 \frac{l^2}{b}\le \widehat v =
 \frac{T_{\rm light}}{T_{\rm massive}}\le b.
$$

If $|\log(v/v_0)|\le d$ relative to the endpoint speed on both
paths, the ratio $\widehat v/v_0$ lies between $e^{-2d}$ and $e^d$.
Under smoothness with speeds bounded away from zero the error
shrinks on short arcs. Timing resolution and unequal turnaround
errors must shrink relative to the shorter flight too. This way of
setting speeds uses local light travel. Withhold its **angle** to
test the light prediction. It requires no remote synchronization.

## Resolution and controls

On a direct convex arc with half-width $q=\pi/n$ require
$0<P\le M$, $Mq<\pi/2$ and $|dP/d\eta|\le L$ at fixed $E$.
At azimuth $z$ from the midpoint,
$|\theta-\pi/2|\le M|z|$. Integrating $|\cot\theta|$
bounds the excursion in $\eta$ by $-\log(\cos Mq)/M$.
Thus the angular average of $P$ differs from its endpoint value
by at most $-L\log(\cos Mq)/M$. Add the sum of corner angle
errors in radians divided by $2\pi$. Exclude turning branches
with zero speed, circular degeneracies, multiple images and
unresolved angular orientation. Reverse the circuit and its orientation convention as a control.

For deficit errors $e_S,e_F$, use the absolute coefficients of
the two fractions. At a held speed $v$ the propagated error is
at most $e_h+e_A/v^2$. Enclose uncertain speeds separately and
require a positive lower bound on $w-u$. In the redshift integral
add $e_A/C_{\min}+|\widehat A| e_C/C_{\min}^2$ per unit radar
distance for estimated $\widehat A$ and both radii bounded below by
$C_{\min}>0$. Include radial interpolation, clock and endpoint
errors. Finite samples alone give no bound between stations.

Run **python3 -IBS two_speeds.py**. For the synthetic conformal
metric $(1+kr^2)$ times flat spacetime, every light path is straight
while $A=-h=kr^2/(1+kr^2)$. For an independent timelike calculation,
use $d\lambda=d\tau/(1+kr^2)$. The Cartesian geodesic equation
reduces to $d^2\mathbf x/d\lambda^2=-k\mathbf x$. At unit
endpoint radius the squared semiaxes sum to $(E^2-1)/k$. The
script uses ellipse tangents to check finite polygons, a held
speed, light and the clock ratio. For semiminor axis $a$ on the
symmetry axis, transverse semiaxis $b_e$ and $q=\pi/n$, the
one-way coordinate duration is
$2E\arcsin(\sin(q)/b_e)/\sqrt k$ since $dt/d\lambda=E$.
Comparing with the straight chord tests the speed estimate. These are analytic controls.
The paid records establish the shared distinctions. Identification
of free probes, stable speeds, angles, clock units, stationary
markers and the entropy-to-area link remains open.

With two distinct source preparations and two repeatable settings
at each station, [reciprocal launches](RECIPROCAL.md) can also
recover the speeds from the endpoint bearings on this branch.
