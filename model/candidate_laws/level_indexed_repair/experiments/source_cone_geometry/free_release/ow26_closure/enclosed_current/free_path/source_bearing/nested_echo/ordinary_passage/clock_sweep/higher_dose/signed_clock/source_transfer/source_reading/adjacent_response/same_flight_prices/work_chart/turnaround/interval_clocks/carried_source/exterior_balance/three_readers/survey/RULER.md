# Which ruler changes when the observers compare reports?

**2a and 2b · Same [weighed source](README.md).** The first
receipts of 14, 31 and 46 support a three-dimensional geometry
of distinguishable preparations. Its fixed-volume area can
respond to the source weight or stay exactly constant. The
difference depends on **which distinctions the reader keeps**.
At equal exposures none of three natural readings pairs its own
report entropy and its own area into a stationary sum with fixed
positive gain.

This tests one candidate calibration for OPH-13 to OPH-16. It
does not identify points in the preparation space with physical
locations. The earlier [gravity paper](../../../../../../../../../../../../../../../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1810) gives a round ruler
for a supplied directional instrument, then a separate flag
instrument for entropy. Here all outcomes of the trial come
from the paid records. The exposure family and choice of ruler
are supplied. The four buyer alternatives do not provide the
paper's continuum of spin measurements.

## One experiment, three records

Give price two probability $q$ and price three probability $1-q$.
Vary the four buyer probabilities $p_i>0$ independently of that
choice, with $\sum_i p_i=1$. These are weights on measured copies.
At price two all three readers recover the buyer. At price three
the [measured partition](README.md) is one of the following.
Hold the closing buyer fixed at 7 or 52 or a verified equivalent.

| Which answers count? | Buyer groups on withdrawal | Number of groups $k$ |
|---|---|---:|
| Five shared answers | All together | 1 |
| 31 alone, 46 alone, or those two together | 0 versus the rest for closer 7, or 5 versus the rest for 52 | 2 |
| 14 alone or all three pooled | 0, 5, and the pair 3 or 25 | 3 |

The second and third rows keep the first payer, local receipt
credit and both delivered counters. Pooling uses the joint
probability of the actual readings. Counting 31 and 46 as independent
copies of the same news would double the information incorrectly.

For a step in $p$ at fixed $q$, take $L^2$ times the Fisher
information per copy. Write $P_g=\sum_{i\in g}p_i$.
The observed likelihoods $q p_i$ and $(1-q)P_g$ give

$$
 d\ell^2=L^2\left[q\sum_i\frac{dp_i^2}{p_i}
 +(1-q)\sum_g\frac{dP_g^2}{P_g}\right].
$$

There are three positive directions. Against the full buyer
ruler, the squared stretches are 1 on the $k-1$ changes of
group weights with internal proportions fixed, and $q$ on the
$4-k$ changes within groups. The two spaces are orthogonal
by summing the internal changes to zero. Thus the three volume
factors are $q^{3/2},q,\sqrt q$. The [exact replay](ruler.py)
rebuilds these projections from the received records. Changing
$q$ adds a positive $L^2dq^2/[q(1-q)]$ term. It supplies no time
direction. Each reader still uses its own clock.

## The areas at a fixed volume

Take a geodesic ball about the uniform buyer distribution,
small enough to stay inside the positive domain for nearby
exposures, before any cut locus. Keep its measured volume fixed
in each tested metric. Set $a=2L$. The four square roots of
the probabilities lie on a unit three-sphere.

* **Five answers.** The metric is round of radius $a\sqrt q$.
  Its boundary area strictly increases with $q$ at fixed volume.
  For angular radius $z$ the volume and area are
  $2\pi a^3q^{3/2}(z-\sin z\cos z)$ and $4\pi a^2q\sin^2z$.
  Differentiating at fixed volume gives $4\pi a^2$ times
  $\sin^2z-\tfrac32\cot z(z-\sin z\cos z)>0$.
  Twice the latter factor times $\sin z$ starts at zero and
  has derivative $3(z-\sin z\cos z)\sin z$.
* **Pooled first records.** Write the square roots in order
  0, 5, 3, 25 as $(x,y,b\cos\phi,b\sin\phi)$.
  The metric divided by $a^2$ is
  $dx^2+dy^2+db^2+qb^2d\phi^2$ with $x^2+y^2+b^2=1$.
  In the chart $\sqrt q\,\phi$ this is locally round with
  **radius $a$ independent of $q$**. Fixed-volume ball area
  stays constant. The domain edges still depend on $q$.
* **31 and 46.** Write the singleton square root as $\cos\chi$
  and the remaining three as $\sin\chi$ times a unit vector.
  The metric is $a^2(d\chi^2+q\sin^2\chi\,d\Omega^2)$.
  Its fixed-volume ball area strictly increases with $q$ on
  the contained branch below. This measurement needs no
  extrapolation through the pole.

## The stationarity test

Use the Shannon entropy of the **same first reading**. In nats
it is $S=H(q)+qH(p)+(1-q)H(P)$, with $H(q)$ binary entropy.
Use all three source arms with equal weights and all four buyers
equally often, so $q=2/3$. Take the two-sided derivative in $q$
with retention and replacement still equally likely given price two.

| Reading | $S'$ | Area derivative at fixed volume and $L$ |
|---|---:|---:|
| Five answers | $\ln 2$ | Positive |
| 31 and 46 | $\tfrac34\ln 3-\ln 2$ | Positive |
| Pooled with 14 | $-\tfrac12\ln 2$ | Zero |

The [saturated-ceiling theorem](../../../../../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) requires $S'+\eta A'=0$
if the proposed regional entropy and calibrated area saturate
the common bound at fixed volume. The table excludes that
identification for each reading for every positive $\eta$.
Even letting a common $L(q)$ drift cannot rescue the five-answer
and pooled readings together. A round ball's area at fixed
volume increases with its curvature radius. If $L'\ge 0$ the
five-answer residual is at least $\ln 2$. If $L'<0$ the pooled
residual has magnitude at least $\tfrac12\ln 2$. This allows
different positive constant gains for the two readers.

**A test even with the source mixture frozen.** Transfer a small
probability from buyer 3 to buyer 0 at the uniform reference.
The pooled entropy increases at $\ln 2/3$ per unit transferred.
The contained round balls are locally isometric, so their
fixed-volume areas still agree for any length scale depending
on $q$ alone. For 31 this entropy slope is $\ln 3/3$ with
closer 7 and zero with closer 52. A later payment changes the
available question even when the source mix stays fixed.

The sign test concerns a proposed physical interpretation of
these exact report distributions. It leaves open which regional
algebra, physical volume, stress and optical comparisons would
satisfy the gravity hypotheses. The [delayed replacement](RESTORE.md)
tests a different choice of historical entropy against future probes.

## Why the area at 31 increases

Divide lengths by $a$. Use angular separation $\gamma$ from the
centre's direction on the remaining unit two-sphere. Put
$\psi=\sqrt q\,\gamma$. Each meridian is round in $(\chi,\psi)$.
The volume density relative to the round three-sphere is

$$
 F=\sqrt q\frac{\sin(\psi/\sqrt q)}{\sin\psi}.
$$

Use meridional rays of dimensionless length $t$ from the centre.
They have the same round meridional trajectories for all $q$.
The azimuth about the centre's direction is constant on each.
For a contained normal ball with $0<t<\pi/2$ and
$0\le\gamma<\pi/2$, $\psi$ increases along nonradial rays by
conservation of $\sin^2\chi\,d\psi/dt$. Its shell area is
$B=\sin^2t\int F\,d\Omega$ over launch directions.

Along each ray $F$ is nonincreasing since $z\cot z$ decreases.
Thus $B_t\le2\cot t\,B$. At fixed $\psi$,
$F_q=(\sin z-z\cos z)/(2\sqrt q\sin\psi)$ for
$z=\psi/\sqrt q$. This is positive and increasing along nonradial
rays since $\sin z-z\cos z=\int_0^z x\sin x\,dx\le z^2\sin z/2$
and $2/\psi>\cot\psi$. Consequently $B_q>0$ and
$V_q\le B_q\int_0^t\sin^2x\,dx/\sin^2t$. As
$2\cot t\int_0^t\sin^2x\,dx<\sin^2t$, the fixed-volume
derivative $B_q-B_t V_q/B$ is strictly positive.

Run **python3 -IBS ruler.py** and **python3 -IBS volume.py**.
The second script compares the shell calculation with an independent
integral over polar slices at three radii. Its output uses lengths
divided by $a$. The derivative argument above gives the sign.
