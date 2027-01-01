# Can O compare durations when the two probes never line up?

**2a and 2b · Conditional prediction.** On the apparatus of
[ECHO](ECHO.md) and the [return loops](../../openRSI/switch/LOOPS.md),
O can read the relative rate of its own clock with two nearby free
probes in arbitrary directions. O compares three final returns at
each launch. With three independent probes the same readings give
the missing rotation and the full local tidal matrix in pilot units.
These are predictions for an effective description. Level-indexed
repair v0.1 still needs to supply the instruments. The final law is open.
[Five collisions and two free directions](three/README.md) give
a separate way to check the clock and its common optical bias.

## The three readings

O launches three distinguishable signals together. Every intermediate
letter, including O, redirects the signal immediately. O measures the
advance of one increasing local phase only at final return.

| Signal | Path | Coefficient |
|---|---|---:|
| X | O A O B O A B A O | 3 |
| Y | O A O B A O B A O | −4 |
| Z | O A B A O A O B O | 1 |

Let $D_{AB}=(3p_X-4p_Y+p_Z)/4$. Assume smooth direct null legs
with speed one in a local freely falling frame of O. Use the same
two probe histories at every launch. Their positions in nonrotating
axes are $\epsilon A,\epsilon B$ to first order in the size of the
array. Bound the remainders smoothly through the order used below.
Take the size label $\epsilon$ fixed along each history. Keep O, A
and B pairwise distinct at first order on the measurement interval.
With dots for proper time at O and $\omega=\dot\phi>0$,

$$
 D_{AB}=\epsilon^2\omega\,W_{AB}+O(\epsilon^3),\qquad
 W_{AB}=B\cdot\dot A-A\cdot\dot B.
$$

Under the common symmetric free deviation law $\ddot A=KA$,
$\ddot B=KB$, we have $\dot W_{AB}=B^TKA-A^TKB=0$. Thus the
ratio of readings at two marks gives their phase rate ratio in the
small-array limit, if the leading reading stays clear of zero. The
probes may shear, spin or change angle. O needs no bearings or range
derivatives for the clock. The calculation works in other spatial
dimensions too. Success alone cannot establish three dimensions.

On an interval of launches integrate $d\phi/|D_{AB}|$ to compare
durations up to one constant multiplier. Two endpoint readings alone
give only a rate ratio. For a second pair CD, reserve its reading at
the last mark. Predict $D_{CD}(b)D_{AB}(a)=D_{CD}(a)D_{AB}(b)$
to leading order. A common time-dependent bias can pass this test.

## Why these paths?

For a leg from $i$ to $j$ write $X_O=0,X_A=A,X_B=B$ and
$l_e=|X_j-X_i|$. Write $s$ for the sum of the earlier leading
lengths. The leading travel time is $\epsilon l_e$. Its coefficient
at order $\epsilon^2$ is

$$
 s\dot l_e+(X_j-X_i)\cdot\dot X_j+u_e .
$$

Indeed the endpoints move for leading times $s$ and $s+l_e$ in
units of the array size. The undirected term $u_e$ is the length
correction from the second-order initial positions. Smooth bounded
curvature in Fermi coordinates changes the flight at order three,
as does the relative acceleration during it. A common phase chirp
contributes $\dot\omega(\sum l_e)^2/2$ at order two.

Each path uses OA four times, AB twice and BO twice. This cancels
the leading times, the chirp, and every additive undirected term.
Count pairs of earlier and later edges by type, regardless of direction.

| Earlier then later | X | Y | Z |
|---|---:|---:|---:|
| OA then AB | 6 | 5 | 2 |
| OA then BO | 4 | 5 | 8 |
| AB then BO | 0 | 1 | 4 |

Each weighted sum vanishes. The reverse counts follow by subtraction
from the product of the counts. Equal-edge pairs have fixed counts.
This removes every $s\dot l_e$. Finally,

$$
 2(X_j-X_i)\cdot\dot X_j=l_e\dot l_e+
 X_j\cdot\dot X_j-X_i\cdot\dot X_i+
 X_j\cdot\dot X_i-X_i\cdot\dot X_j .
$$

The first term cancels, the next difference telescopes. Only AB and
BA can contribute to the last difference. Their signed counts are
$0,-2,0$ for X,Y,Z. The weighted count is eight, giving the factor
four in the reading. No tip supplies a timestamp.

If both velocities come from one symmetric velocity gradient,
$W_{AB}=0$. This includes initially comoving tips and pure
expansion. If both Jacobi fields start at zero this comparison
also vanishes. Angular motion is unnecessary for more general
initial data. For $A=1$ and $B=3+\tau$ on one line it is $-1$.
For aligned tips a leg passing another tip must continue through
without interaction. A signal large enough to resolve at finite
size may still be a third-order term. The array must remain small
and the remainder controlled throughout the transfer interval.

## Three tips measure the whole local response

Use three independent columns $J$ and the leading echo ranges in
phase units on the same histories. Divide ranges by $\epsilon$ and
the pair readings by $\epsilon^2$ and take the smooth limits.
Use a common size convention for both. In the notation of
[FIVE](FIVE.md), $F=\omega J$, $G=F^TF$ and $M_{ij}=\omega W_{ij}$.
With primes for local phase, $F^TF'-(F^TF')^T=-M$. Hence

$$
 U=F^{-1}F'=G^{-1}(G'-M)/2,\qquad
 \rho=(\log |M_{ij}|)'
$$

using a resolved nonzero pair for the second formula. All nonzero
pairs must give the same rate. An overall constant array size cancels.
Differentiate $F$ twice using $d/d\tau=\omega d/d\phi$. This gives
$F''-\rho F'=\omega^{-2}KF+\rho' F$. Therefore

$$
 J^{-1}(K/\omega^2)J
 =G^{-1}(G''/2-U^TGU-\rho G'/2)-\rho'I .
$$

The right side uses at most second phase derivatives of $G,M$.
A free triplet with every $W_{ij}=0$ supplies no clock here.
The extra moving probes of ECHO can then help. A time-dependent
calibration of the leading echo ranges alone breaks this recovery.
A common effective tidal response still needs a source comparison.

## Can another free trajectory be predicted without derivatives?

For a fourth tip with displacement $B=Jc$, read its three initial
comparisons $m_i=\omega(B\cdot\dot J_i-J_i\cdot\dot B)$ and its
initial coordinates $c$ using the initial range survey. Withhold
all its later comparisons and ranges. On a common free release
$m(\phi)$ must be its initial value times the rate ratio supplied
by the three base probes. Substitution gives

$$
 Gc'=Mc-m .
$$

O can now predict the later fourth-tip squared radius $c^TGc$ and
the three squared separations $(c-e_i)^TG(c-e_i)$ in phase units.
Only $G,M$ through the interval enter the integration. No derivative
of a noisy distance is needed. The signal measurement at release
is essential. A change of initial transverse velocity can preserve
all four initial distances and change the later readings.

This is also a test of free motion on the assumed geometry.
Differentiate the three unscaled brackets in proper time. Their
derivatives form $J^T(KB-\ddot B)$. Since $J$ is invertible, the
three brackets are constant exactly when this tip obeys the same
deviation equation. Agreement at sampled dates tests only the
sampled implications.

## What is left free by the three base probes?

Suppose the smooth survey gives positive definite $G$ and skew $M$
with $M$ an everywhere positive scalar multiple of a single nonzero
matrix. Select the corresponding positive rate $\omega$ up to a
constant. Solve $F'=FU$ starting from any factor of the initial
Gram matrix. Both $F^TF$ and $G$ solve $H'=U^TH+HU$ with the same
initial data. They agree, and $F$ remains invertible. Thus
$J=F/\omega$ has the required constant brackets. Differentiating
them shows that $J^T\ddot J$ is symmetric, so $K=\ddot J J^{-1}$
is symmetric. Initial orthogonal choices rotate or reflect the
entire reconstruction. If $M=0$ throughout, every smooth positive
rate passes this argument. These facts give a local deviation
description. They leave the source, the dimensional interpretation
of the records and the existence of the optical instruments open.

## A bias that passes even the fourth-tip test

Allow a smooth common slowness $h(\tau)>0$ in the rest frame of O
during each launch. Suppose every leg covers its local spatial
distance by integrating $d\tau/h$. In that optical date the same
leg expansion applies, but the velocities are $h\dot J$ and the
phase rate is $h\omega$. Thus the range squares and all the
three-return comparisons gain the same factor $h^2$. Both sides
of the fourth-tip test change by that factor. Even agreement on
the entire fourth history can therefore leave a wrong clock.

With $b=(\log h)'$, the inferred quantities become $U+bI$ and
$\rho+2b$. Substitution shifts the inferred tide by
$-(\rho b+b^2+b')I$. This is the scalar ambiguity in ECHO, now
for the combined apparatus. A bound on $|\log(h_b/h_a)|$ must be
doubled in the log rate ratio. A constant gain cancels in ratios.
A varying cost per length needs an independent check.

## What delay could counterfeit this clock?

A delay of $\epsilon^2 d$ on each A to B leg adds
$\epsilon^2\omega d$ to the reading. A delay on the reverse leg
subtracts it. This can counterfeit an entire clock history. The
opposite delays of equal size cancel. An unmodelled wait of order
$\epsilon$ can spoil the moving-endpoint cancellation even when the
wait depends only on the station.

For example take constant waits $\epsilon w_i$ at each intermediate
station. Write $a=|A|$, $b=|B|$ and $g=|B-A|$. Each earlier
wait shifts a later leg by its length derivative times the wait.
Summing those terms gives the following addition to $D_{AB}/\epsilon^2$,
$$
 \frac{\omega}{2}[\dot a(w_O-w_A)+\dot b(w_B-w_O)+\dot g(w_A-w_B)].
$$
This part vanishes for equal waits or constant side lengths. An
order-one relative acceleration also affects the leading reading.
For stationary collinear initial tips at $1,2$ give A unit outward
acceleration, independent of array size. Including its displacement
$t^2/2$ at each endpoint shifts the leading coefficient by $6\omega$.
Thus free motion matters even within one comparison.

If a relay can repeat its **entire** wait, run the same comparison
with one, two and three consecutive applications at every redirect.
Reserve four. Each wait may depend on the turn and the launch date.
It must have a repeatable, smooth, near-identity map
$t\mapsto t+\epsilon a(t)+\epsilon^2 b(t)+O(\epsilon^3)$.
Match the emission and histories, with no interaction between copies.

Repeating a wait $n$ times gives coefficients $na$ and
$nb+n(n-1)aa'/2$ in the date coordinate. Composing with other waits
and flights adds only products of two first-order terms at second
order. So each final phase is quadratic in $n$ through that order.
For the reading $D_n$ the prompt estimate and test are

$$
 D_0=3D_1-3D_2+D_3+O(\epsilon^3),\qquad
 D_4=D_1-3D_2+3D_3+O(\epsilon^3).
$$

A fixed handling cost outside the repeatable part passes the reserved
test and remains in the estimate. Without independent bounds on
such a directional cost this method leaves the clock ambiguous.

If each final phase advance has absolute error at most $e$, the
single reading has error at most $2e$, the extrapolation $14e$ and
the reserved residual $16e$, before the finite-size remainder.
Include bounds on that remainder, directional latency, launch skew,
unwrapping and the free-motion residual in the error. For external
accelerations $f_A,f_B$ the bracket changes at rate
$B\cdot f_A-A\cdot f_B$. Bound its integral before transferring a
clock. Require intervals away from zero before dividing, bounds on
variation between launches for integration and positive lower bounds
on the least eigenvalue of $G$ for tides. The second derivatives also
need controlled derivatives of the remainder and sampling errors.

The receipt counts in [the six-home comparison](loops/SOURCE.md)
do not certify prompt null relays, freely moving tips or these errors.
A single payment is not an end-to-end directed signal. No absolute
second, gravitational source or particle mass has been measured.

Run **python -IBS clock_three.py** for the [path algebra](clock_three.py),
2,592 rational launches, 432 wait controls and the acceleration example.
Run **python -IBS retarded.py** for [direct intersections](retarded.py)
in flat space without expanding the legs. With the chosen linearly
moving tips and phase $t+t^3/3$, reducing the array size by 100
reduces the relative error by more than 90 at all three launch marks.
Run **python -IBS motion_three.py** for the [motion checks](motion_three.py),
128 rational rate and tide controls and the fourth-tip forecast.
