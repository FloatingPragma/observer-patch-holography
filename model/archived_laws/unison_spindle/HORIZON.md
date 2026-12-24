# What can observer 0 reconstruct from the incoming sky?

**2a · An observer can construct a regular field in three spatial
directions and time.** The input is a sequence of actual measured
impulses from eight settled Spindle spheres. In three of the four
larger histories the resulting field needs variation along all
three directions at the proposed hand rate. A flat continuation
also describes the electric reports. The data leave the curvature
and the meaning of the outgoing signal open.

[Input records](manifest.json) · [Incoming measurement](incoming.py) ·
[Controls](incoming.json) · [Interior reader](horizon.py) ·
[Readings by sphere](horizon.json) · [Independent checks](test_horizon.py)
· [Outgoing test](OUTGOING.md) · [Quantum noise](NULL_CURRENT.md)

## From an observer's journal to a prediction

**1 · Repair.** The law, bookings, memory, random preparations
and delivery schedules are unchanged. The archive contains **58**
active writes at 80 homes and **362** at 320 homes. Each active
label summarizes reports from the corresponding origins. Use
the two [verified deliveries](INBOXES.md) once per history.
The receiver can do this calculation after receipt. Some reports
arrive well after the labels they describe.

**2b · Which observers agree?** Receivers 0 and 79 on L1 or
0 and 319 on L2 compare the same transactions, origin labels and
meter readings. They can reproduce the same computation given
the same angular convention. This is one sky assembled by a
receiver from earlier reports. The experiment has no measured
translation relating two observers' centres.

**2a · The comparison.** Use the [two angular bands and error
model](SHELL_WAVE.md) with the [surface frame](../unison_loom/surface.py).
The opening differences and signed transfers are recorded settings
and words. The force estimate $X_i=J_i-hkG_i$ predicts the electric
increment $I_i$. Use the closing $C_i$ and next opening $O_{i+1}$
as two separate instruments for $P_i=\sum_{j\le i} I_j$. Average
the pair to form $Y_i$, retaining just the closing on the final
write. There are 3,360 components in all. This test requires no
long replay of the nonlinear link dynamics.

| Prediction for the electric report | Squared residual after whitening | Upper tail |
|---|---:|---:|
| Accumulate all measured impulses | 3,384.77 | 0.378 |
| Omit transfers | 3,641.16 | 0.000409 |
| Omit loop force | 10,287.72 | below numerical range |
| Keep just this write's impulse | 5,719.72 | $7.49\,10^{-127}$ |

Each row propagates only the errors of the instruments it uses.
For accumulation let $L$ be lower triangular with unit entries
on and below the diagonal. The residual covariance in each mode
is $\operatorname{diag}(v)+\sigma^2 LL^\top$ with $v_i=1.5$
except $v_T=3$. The last row uses the identity in place of $L$.
Full accumulation is an independently checked consequence of the
repair equation. Its success alone cannot tell us the geometry.

## An incoming reading on the observer's past horizon

A second-order field on a finite sphere typically needs two compatible
traces. The [tested prescriptions](SHELL_WAVE.md) fail. On a past
null surface one can instead specify an incoming profile. For the
free-field setting see [David, Fischer and Neiman on cosmological
horizons](https://arxiv.org/abs/1906.01058). The calculation below
specifies our field, apertures and clock.

Make the following assignment for a single receiver. Give aligned
origins a common sampling period in its central chart. The [hand](CLOCK.md)
with supplied reference proportional to $3^{-G_{\rm hand}}$ would
give modular increment $\mu=\pi/(6\log 3)$. Try $K=2\pi\mu=2.99457$,
$10^{-4}$ and zero per period. No hand is placed on a null surface.
The label $v$ is advanced time in the receiver's chart. It is a
hypothesis that a write samples one such interval. It is also a
hypothesis that each receiver can use this assignment. Identifying
distant home positions with freely receding clocks at the hand
rate already fails the [reciprocal delivery test](INBOXES.md).

Use the optical metric and symbols of the [shell test](SHELL_WAVE.md).
Let $j_\ell(v)$ be one angular coefficient of the incoming derivative.
Set its integral across interval $i$ equal to $I_i$. For examples
choose the pulse $30s^2(1-s)^2 I_i$ with $s=v-i+1$ in $[0,1]$.
For the reduced field $f=r\phi$ with $r=NS$, use

$$
f_\ell(t,x)=\int_{t-x}^{t+x}
P_\ell\left(\frac{\cosh Kx-e^{K(t-v)}}{\sinh Kx}\right)j_\ell(v)\,dv .
$$

Here $P_\ell$ denotes a Legendre polynomial. At zero rate its argument
is $(v-t)/x$. At the incoming limit $x\to\infty$, $t=v_*-x$,
the argument tends to 1 for a fixed earlier $v$. With an integrable
past the incoming value is the accumulated signal up to $v_*$.
The initial baseline must match $P_0=0$. At finite $x$ use only
windows with $0\le t-x<t+x\le T$. No future reports or assumed
signals beyond the archive enter such a window.

To check the construction take $K>0$ and write

$$
m=e^{-Kt}\cosh Kx,\quad y=e^{-Kt}\sinh(Kx)\,\hat r,\quad
e^{-Kv}=m-n\cdot y,\quad
J(e^{-Kv},n)=j(v,n)/(K e^{-Kv}).
$$

The orientation of $n$ is conventional. The physical field is
$2Km\int J(m-n\cdot y,n)\,d\Omega/(4\pi)$. Every summand before
the conformal factor is a wave on a null plane in the flat
coordinates. Multiplication by $Km$ gives the conformally coupled
solution for $ds^2=K^{-2}m^{-2}(-dm^2+dy^2)$. Integration over the
direction cosine gives the displayed kernel. At $y=0$ the receiver
is at the origin for every $t$. With $\tau=-\log(m)/K$ and
$z=y/K$, the metric reads $-d\tau^2+e^{2K\tau}dz^2$.
This produces an expanding chart by construction. No independent
recession measurement has fixed its scale factor.

**One example.** On L2-6093 take $x=1$, $t=1$ at the hand rate.
The first dipole coefficient of $r\phi$ is 0.100 from the measured
impulses and 1.675 from successive closing differences. The
standard error of their difference is 1.917. At all 164 such
ends the 1,312 component differences give 1,226.70 after whitening.
For an integral matrix $B$ and first difference $D=L^{-1}$ use
$3BDD^\top B^\top+\sigma^2 BB^\top$.
Both estimates are transforms of the electrical comparison.
There is no additional detector at depth. Changing the interpolation
also changes the values between directly sampled events.

## Can the observer discard one spatial direction?

Test for a fixed missing spatial direction at the centre in this
rest frame. For smooth intervals the first terms of the dipole
and quadrupole of $\phi$ are respectively

$$
\frac{2x}{3}(\partial_t+K)j_1,\qquad
\frac{2x^2}{15}(\partial_t+K)(\partial_t+2K)j_2 .
$$

These follow by expanding the angular average through second
order. Use the derivative identities across joins, in the weak
sense if necessary. If a direction $n$ is absent, the gradient
along it vanishes, as do both transverse components of the Hessian
applied to $n$. The monopole can change the trace. Higher harmonics
do not contribute at these orders. Therefore in that direction
the accumulated dipole must be a linear combination of
$1,e^{-Kt}$. The two mixed accumulated quadrupoles can additionally
contain $e^{-2Kt}$. At zero rate these spans are polynomials of
degree one and two. The nuisance terms allow unknown initial data.
The test uses the sampled cumulative values directly and needs no
choice of pulse between them.

For each run take the eight columns $LX$ before the last write.
For each degree separately remove its nuisance span and orthonormalize
the columns. Conditional on this independent template, project the
paired measurements $(C_i+O_{i+1})/\sqrt6$ onto those eight time
directions. Write the resulting dipole rows as $d_a$ and map the
five quadrupoles to trace-free symmetric $Q_a$ using a Frobenius
orthonormal basis in the measured angular order. For a fixed true
missing axis the statistic

$$
F(n)=\sum_a (d_a\cdot n)^2+2\sum_a
\left(\|Q_a n\|^2-(n^\top Q_a n)^2\right)
$$

has a chi-square law with 24 degrees of freedom. The minimum gives
a conservative exclusion. To bound it on the entire sphere, cover
three faces of a cube with $256^2$ normalized cell centres each,
using antipodal symmetry. The nearest chord has length at most
$\sqrt2/256$. At the minimum the gradient is radial. With
$A=\sum_a(d_a d_a^\top+2Q_a^2)$, Taylor's inequality on the unit
ball costs at most
$(2\|A\|+16\sum_a\|Q_a\|_F^2)2/256^2$ plus $10^{-7}$ for
roundoff. Indeed the gradient norm is bounded by
$2\|A\|+8\sum_a\|Q_a\|_F^2$ and the Hessian norm by
$2\|A\|+24\sum_a\|Q_a\|_F^2$. The linear term uses half the
squared chord length. This is a numerical bound with a floating
point allowance.

| L2 history | Hand rate, upper tail | Flat, upper tail | Difference control |
|---|---:|---:|---:|
| 6093 | $3.10\,10^{-8}$ | $6.57\,10^{-6}$ | 0.934 |
| 7093 | 0.00159 | 0.0285 | 0.739 |
| 8093 | 0.000121 | 0.389 | 0.613 |
| 9093 | 0.0609 | 0.478 | 0.999 |

The control uses the cancelling electric difference and the
eight unadjusted templates. Comparing with 0.05/4 within each
rate gives three exclusions at the hand rate and one at zero.
These are exploratory comparisons after looking at other projections
on the same records. A smaller tail tests a missing axis **within**
a continuation. It is no evidence for choosing that continuation
over another. In particular, an angular field on a surface can
encode all of these coefficients. The experiment establishes
neither observer-independent dimension nor a measured causal cone
in the interior.

## A measured candidate for a source

Let $V=D\operatorname{diag}(v)D^\top$ and concatenate the independent
runs and modes as blocks. Conditional on $X$, project $DY$ on
$w=V^{-1}X$ and also on $w=X$. Each projection has variance
$w^\top Vw$. Subtract 1.960 standard errors and keep the positive
part. Its square divided by $\|w\|^2$ is a lower limit on
$\sum I_i^2$ by [Cauchy's inequality](Fringes.lean). The two
one-sided 97.5% limits hold together with at least 95% coverage
under the detector model.

| Weight | Signal in standard errors | Cancelling meters | Lower squared signal |
|---|---:|---:|---:|
| Inverse covariance | 24.80 | 1.13 | 0.189 |
| Direct | 7.27 | −0.15 | 72.61 |

The first weight detects slow cumulative changes well but gives a
weak norm bound. For any unit-interval interpolation of the **mean**
incoming derivative, Cauchy and angular orthogonality give
$\int dv\,d\nu\, j^2\ge\sum I_i^2$, summed over the eight histories.
Here $d\nu=d\Omega/(4\pi)$. The chosen smooth pulse gives $10/7$
times the sum for the eight modes. This is squared signal in the
proposed units. Identifying it with a conserved physical stress
requires a normalization, a stress prescription and the response
to the same measured source. The [null balance theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2696)
also requires the corresponding null curvature readings. No such
area measurement is inferred from this bound. The [beam calculation](FOCUSING.md)
gives the required optical response if this same signal supplies
the conformal scalar stress and null balance holds.

The next discriminating comparisons are a calibrated [outgoing
reading](OUTGOING.md), matched changes of centre and gain as in
the [inside-sky proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2093),
and an independent area or clock response to that same source.
