# How far apart must homes 11 and 8 be?

**The shortest separation of the two closed triangles is 58.2825°.**
In the earlier optical cap with immediate visibility this costs more
than **0.80947 wall periods each way**, even allowing different
positions within each home on departure and return. A six-period
trip then costs more than **0.22254 periods** of elapsed time compared
with staying at 11, if the lapse never exceeds its wall value.
These are conditional predictions for the [return test](FAR_PLAN.md).

[Reader](patch.py) · [Certified intervals and receipt hashes](patch.json) ·
[Controls](test_patch.py) · [Timing inequality](ReturnBound.lean)

## 1 and 2a · Inputs from the delivered comparisons

Use the [angular Gram matrix](../exchange/chart.json) recovered from
the second and third imaginary triplet reports on [settled bearing
histories](../exchange/bearing_receipts.json). The [inversion](../exchange/DEPTH.md)
uses opposite controlled pulses, a calibrated response and its
conserved direction. The result gives dot products of corner
directions up to calibration error. Assign each home to the radial
projection of the closed triangle spanned by its three reported corners.
That is a physical localization hypothesis. The [288 matched
histories](far_receipts.json) agree on this incidence with the earlier
bearing data. The reader checks the gains of both routes, including
11 → 12 → 17 → 8 → 17 → 12 → 11 in 144 of those histories.

Recheck the following pairs in the [bearing archive](../exchange/bearing.npz).
Each pulse is a change of a first-contact gain from −1 to +1 on
**an edge**, with no other gains through write 25. Take half the
positive minus negative electric close at the other edge, once per
origin write. The first close is lag zero. The first nonzero shift
above $10^{-8}$ gives the same lag at $10^{-10}$ and $10^{-6}$.
The reader checks the active commitments and 20 delivery seals of
each of the six settlements. The reference interval is
$\pi/(6\ln 3)$ per active origin write.

| Directed edges | Sweep indices, − and + | Half-difference at onset | Lag |
| --- | --- | ---: | ---: |
| 0 → 10 | 0, 1 | −0.00472337 | 3 |
| 10 → 0 | 16, 17 | −0.00472337 | 3 |
| 0 → 7 | 0, 1 | −0.13285381 | 1 |
| 7 → 0 | 10, 11 | −0.13285381 | 1 |

Reversed preparations test reciprocity. These paired measurements
share errors within each sweep. They do not establish that an observer
can resolve the onset from one noisy reading.

## 2b · Minimize over both home patches

Write $c=1/\sqrt5$. In each triangle distinct unit corners have
dot product $c$ in the regular chart. The cross block,
with rows at 11 in order $(3,4,2)$ and columns at 8 in order
$(10,7,6)$, is

$$
\begin{pmatrix}
-c&-c&c\\
-c&-1&-c\\
c&-c&c
\end{pmatrix}.
$$

The maximum normalized dot product is positive. At such a maximum
one may delete corners 4 and 7. Their unnormalized contribution
to the numerator is negative and to the squared norms positive.
What remains is a pair of projected arcs. Apply the [earlier
two-edge inequality](../echo/PATCH.md) to directions $v_2+r v_3$
and $v_6+s v_{10}$, allowing $r,s\ge0$ and endpoint limits.
With $A=r+s$, $B=rs$ and $L=(1+2cr+r^2)(1+2cs+s^2)$, the dot
product is $c(1+A-B)/\sqrt L$. Direct expansion gives

$$
2L-(1+c)(1+A-B)^2 =
(1-c)[(1-A)^2+B^2]+(2c-2/5)B+(2+6c)AB \ge 0.
$$

Equality holds for a midpoint against a corner at $(r,s)=(1,0)$
or $(0,1)$. Thus the largest cosine is
$m=c\sqrt{2/(1+c)}=\sqrt{(5-\sqrt5)/10}$, the minimum chord in
units of the radius is $\sqrt{2-2m}=0.97392904\ldots$, and the
minimum angle is $\alpha=\arccos m$. No single choice of a shared
boundary between 11 and 8 can reduce this to zero. As a control,
placing each station at its projected centre would instead use
$\arccos(-1/3)=109.4712\ldots^\circ$.

### Calibrate time from both directions

Use the [optical cap](../radar/OPTICAL.md) with a common time unit
for these radar settings and the hand experiment. Assume equal
stationary wall periods, a fixed offset per station across all
directions, reciprocal fastest travel and a common geometry across
preparations. In the main comparison localize the radar contacts
at the projected midpoints of their reported edges. The corner
pairs 0, 10 and 7 are $(0,1)$, $(2,4)$ and $(1,8)$ respectively.
The chart then gives $\beta=144^\circ$ for 0–10 and
$\gamma=60^\circ$ for 0–7. These are **edge midpoint** angles,
independent of the allowed home positions in the hand comparison.

Let $\lambda$ be a common detection latency minus any launch advance,
in periods measured from the first close. If the first affected
sample reports the fastest arrival with exactly this shift, lag $k$
for offsets $a,b$ gives

$$
k-1+b-a < D+\lambda \le k+b-a .
$$

Add the reverse comparison to eliminate both offsets. The clocks
need no shared zero. Thus $D_\beta+\lambda>2$ and
$D_\gamma+\lambda\le1$. With immediate visibility and no advance,
$\lambda=0$. If visibility can be delayed arbitrarily for each
target, only deadlines remain and no lower bound follows this way.

On a cap of a three-sphere with boundary angle
$0<\chi_b\le\pi/2$, boundary optical radius $R$ in wall periods
and $x=\sin\chi_b$, the shortest travel time between wall points is

$$
D_\theta=(2R/x)\arcsin(x\sin(\theta/2)).
$$

This assumes geodesic propagation with no exterior shortcut. The
short arc stays in the cap, since normalizing a convex combination
of endpoints keeps the last coordinate at least $\cos\chi_b$.
For $z\in[0,\pi/2]$, $\arcsin(x\sin z)$ is increasing and concave.
Its second derivative is
$-x(1-x^2)\sin z/(1-x^2\sin^2 z)^{3/2}$, with the linear case
at $x=1$ taken separately. Consequently $D_\theta/\theta$ decreases
weakly, and the following bounds hold throughout this family.

* With $\lambda=0$, $D_\alpha\ge(\alpha/\beta)D_\beta>2\alpha/\beta$.
* Even an unknown common $\lambda$ cancels in
  $D_\beta-D_\gamma>1$. Since $\alpha<\gamma$, concavity gives
  $D_\alpha/\alpha\ge(D_\beta-D_\gamma)/(\beta-\gamma)$.
  The same comparison tolerates different latencies if their
  difference is bounded. For $\lambda_\beta-\lambda_\gamma\le u$
  replace 1 by $1-u$.
* Keep immediate visibility but allow arbitrary radar locations on
  the wall. Their angular separation cannot exceed $\pi$, so
  $D_\alpha>2\alpha/\pi$ still follows.

For a sensitivity check, a hemisphere with $D_\theta=0.70\theta$
in radians and $\lambda=0.25$ fits all the visible [bin
classes](../radar/optical.json). It gives $D_\alpha=0.71205\ldots$,
violating the immediate-visibility floor while respecting the
common-latency floor.

### What this predicts for a moving clock

Assume the two histories agree on departure, reunion, and six wall
periods at rest. Let $\tau$ be the travelling hand's elapsed proper
time in the same units. In a metric $N^2(-dt^2+d\ell_{\rm opt}^2)$
with $N\le\kappa$, unit local signal speed and stationarity of the
optical geometry, a leg of duration $a$ spanning optical distance
at least $d$ obeys $(\tau_{\rm leg}/\kappa)^2+d^2\le a^2$.
Integrate the local rate $N\sqrt{1-v_{\rm opt}^2}$ and use concavity
and the lower bound on total optical length. The two legs need not
take equal time. Applying [the segment sum inequality](ReturnBound.lean)
to a total of six periods gives $\tau\le\kappa\sqrt{36-4d^2}$.

| Hypotheses | One-way $d$ exceeds | $6-\tau$ exceeds if $\kappa=1$ |
| --- | ---: | ---: |
| Closed patches, radar midpoints, immediate visibility | 0.80947952 | 0.22254626 |
| Same positions, unknown common latency | 0.69383959 | 0.16267642 |
| Closed patches, arbitrary radar points, immediate visibility | 0.64758361 | 0.14145565 |
| Home centres as a control, radar midpoints, immediate visibility | 1.52043361 | 0.82765754 |

The first row would require $\kappa>1.03851$ for a full six
proper periods. For a measured lower bound $6-\epsilon$, use
$(6-\epsilon)/\sqrt{36-4d^2}$ instead. A transfer interpreted as
an internal exchange without spatial travel, an independent clock
rate change or a failure of the angular localization removes a
premise. No gravitational field is inferred from contact labels.

### Numerical tolerance

The maximum absolute residual of the used dot products against
the regular chart is below $7\times10^{-15}$. To check rounding,
allow any Gram matrix within $e=10^{-12}$ entrywise on these blocks.
For coefficients summing to one, each quadratic form and each cross
product differs by at most $e$. In the regular chart the squared
norm is at least $h=(1+2c)/3$ for any such convex combination.
The normalized dot product for the patches is therefore at most
$(m+e/h)/(1-e/h)$ and the radar cosine is at least
$(\cos\beta-e/h)/(1-e/h)$. Using the resulting smaller angle and
larger calibration angle still gives $d>0.80947952205$. The
[interval calculation](patch.json) uses 128-bit Arb arithmetic
and outward rounding. This checks numerical error. The transfer
of the geometry and the interpretation of the detector bins are
physical assumptions of a different kind.
