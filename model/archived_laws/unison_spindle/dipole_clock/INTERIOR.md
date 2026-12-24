# Two different interiors with the same low-band readings

**2a · What each receiver can calculate.** After [delivery](README.md),
home 0 can use the first electric differences and the sequence of
load transactions to predict three other readings per mode and write.
Home 319 has the same inputs and can check the same predictions.
The predictions survive a direct propagation of the radial modes
in a ball. A growing ball with positive null convergence gives the
very same answers. This is a nonuniqueness result for a specified
measurement menu.

| [Direct radial calculation](bulk.json) | Readings | Squared error in noise units | Upper tail | With the magnetic drive omitted |
|---|---:|---:|---:|---:|
| Neutral | 41,400 | 41,541.05 | 0.311 | 124,637.58 |
| Check | 21,576 | 21,325.28 | 0.887 | 57,092.63 |

The table uses classical Gaussian detector errors. Individual upper
tails range from 0.0137 to 0.949. The same finite quantum pointer
comparison as on the [surface](BANDS.md) applies by canonical
equivalence. These are conditional checks on known histories.
The [third band](BANDS.md) fails. A local wave equation **between**
impulses leaves the source and its spatial support to be justified.

## Construct the ball

Take a unit ball with time $u=vt$ where $t$ counts writes.
Let $\psi$ solve the flat massless wave equation. Impose
$\partial_r\psi+\beta\psi=0$ at the wall. The regular radial
profiles are the [spherical Bessel functions](https://dlmf.nist.gov/10.47)
$j_\ell(q_\ell r)$ with $q_\ell$ the first positive root of
$q j'_\ell(q)+\beta j_\ell(q)=0$. Use the first radial multiplet
at degrees one and two. Match the angular bases by the closest
orthogonal map to the received modes in the corner area weights.
Normalize the radial profiles in $r^2dr$. The unobserved modes can
be present and orthogonal to the instrument. A point detector on
the wall would generally mix radial modes. Their selection is supplied.

The two low layout phases $\theta_\ell$ fix two calibration
parameters given the chosen integer windings. Solve

$$
v q_1=\theta_1+4\pi,\qquad v q_2=\theta_2+6\pi.
$$

[The solution](wall.json) has $\beta=0.3626438720$,
$v=5.379604130$ wall radii per write, $q_1=2.368034$ and
$q_2=3.558929$. Keeping all stations at their detector directions
permits every ordered flight at arc length even with equal origins.
This is a schedule with spare time. No timing record selects these
windings. The implied third phase modulo $2\pi$ is 0.14097, far
outside the two resolved responses.

For a mode let $\varphi=vq_\ell$, $\omega=\varphi/h$,
$k=\sqrt{2-2\cos\varphi}/h$ and $B=k\sqrt{\varphi/\sin\varphi}$.
Use oscillator coordinates $Q=P/B$, $\Pi=B(hP/2-X)$.
Their transformation from $(X,P)$ has determinant one.
The initial $P$ has zero mean, and $X$ starts at the projected
opening contrast. The actual signed load increment supplies $J$.
The [conditional replay](../field_transfer.py) supplies $m$.
For $I=J-hkm$ displace $(Q,\Pi)$ by $(I/B,BhI/2)$, then rotate
through $\varphi$ at frequency $\omega$. The opening, loop and
closing means are $BQ$, $k(hBQ/2-\Pi/B)+m$ and $BQ'$.
The [direct calculation](bulk.py) agrees with the surface means
to $2.84\times10^{-13}$ across both panels.

As a check without calculating $m$, compare the actual closing
minus opening minus $J$ plus $hk$ times the **measured** loop.
Its classical variance is $(2+\alpha h^2k^2)/s$, with $s=1/3$
and the loop variance factor $\alpha$ from the layout. The summed
squares in these units are 13,767.5 on 13,800 entries and 6,962.0
on 7,192 entries. This checks one balance. It uses the measured
loop in place of a forecast of that loop.

## 2b · A change of gravity invisible to these instruments

The construction uses a property of the
[conformally coupled scalar](https://arxiv.org/abs/2002.05221).
For $0\le t\le640$ set

$$
D=1-b(t)(1-r^2),\quad g=D^{-2}(-du^2+dr^2+r^2d\Omega^2),
\quad \phi=D\psi.
$$

Compare $b=0$ and $b=0.05+0.10t/640$. The two choices are
examples. The chart origin is arbitrary and coincides with the
first active opening for this test. The wall has $D=1$ and the
same proper time in both metrics. The two null cones coincide
at every event. In four dimensions

$$
(\Box_g-R_g/6)(D\psi)=D^3\Box_{\rm flat}\psi .
$$

This follows by substituting
$\Box_g f=D^2\Box f-2D\,\partial D\cdot\partial f$
and $R_g=6D\Box D-12\,\partial D\cdot\partial D$.
The conserved symplectic integral is unchanged because the field
factors cancel the metric factors and the derivative of $D$
drops out of the antisymmetric combination. Transport the same
initial Gaussian and pointer couplings under this map. This gives
the same finite joint probabilities for the selected modes. This
claim concerns the linear measurements, with no assertion of
equality for gravitational stress or renormalized observables.

On the wall $\partial_n\phi=\partial_r\psi+2b\psi$. The trace
of the wall's extrinsic curvature with outward normal is $K=2-6b$.
The same boundary rule
$\partial_n\phi+(K/3+\beta-2/3)\phi=0$ therefore works in either
metric. The wall curvature term is an assumption.
[Lean](Wall.lean) checks the cancellation. The wall amplitudes,
tangential time derivatives and the transported modal probes
are indistinguishable. This argument uses no boundary duality.
[Bulk reconstruction from smeared boundary operators](https://arxiv.org/abs/hep-th/0606141)
motivates asking which smearing is available. Here the radial selection,
source and detector gains are external. There is no assumed AdS vacuum.

**What an interior observer could distinguish.** In the growing
example a stationary central clock runs at $1/(1-b)$ times the
wall rate. On the chosen orthogonal slices the volume of the
stationary congruence, relative to the flat ball, is
$3\int_0^1r^2D^{-3}dr$. It rises from 1.064 to 1.217 over the
illustrative 640 writes. The longest run ends at 605. The wall
area stays fixed. [Interior predictions](bulk.json) give the
conditional field means halfway down the radius towards home 0.
These numbers are predictions of each choice of geometry.

For a radial null ray in flat coordinates with tangent $k=(1,e)$,
$|e|=1$, write dots for $u$ derivatives. Then

$$
R_{kk}=2D^{-1}\partial_k^2D
=2D^{-1}(2b+4\dot b\,x\cdot e)
$$

for the linear profile. This is strictly positive even for the
most inward direction. A pencil emitted from the wall along a
diameter has angular diameter distance $s/D$ at coordinate path
length $s$ before it hits the opposite wall. An affine parameter
normalized at emission satisfies $d\lambda=ds/D^2$. The incoming
slope there is $D-sD'=1-4b_{\rm arrival}$ instead of one.
This is a concrete difference in beam focusing at the same
arrival time. The [finite checks](Wall.lean) take the derivative
and curvature formulas as hypotheses.

The stress needed for that metric is an open premise. For example,
the conformal Einstein tensor is
$G_{ab}=2D_{,ab}/D+\eta_{ab}[-2\Box D/D+3(\partial D)^2/D^2]$.
It requires $D^2G_{uu}=12b(1-b)+3D_u^2$. Defining a source by
this expression would put the answer into the premise. The
[OPH null balance](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2767)
requires a measured source and the corresponding area response.
The [earlier source comparison](../FOCUSING.md) uses a different
incoming-field dictionary. Identifying the source and calibrating
the area response here remain open.

## Could the second electric meter measure the missing derivative?

[The test](wall.py) treats the closing $C_t$ as a reading of the
instantaneous boundary amplitude in the selected mode, with the
known radial normalization absorbed in the instrument. Give the
next opening $O_{t+1}$ the same gain on $-\partial_n\phi/\beta$.
Between impulses this predicts a ratio $a_t=1-2b(t)/\beta$.
No unknown amplitude is fitted. For weights $w$ equal to the
conditional closing forecasts, compare
$\sum w(O-a_t C)$ with standard error
$\sqrt{3\sum w^2(1+a_t^2)}$. The weights use no meter errors.
The same comparison applies with a shared uncertain amplitude
and independent pointer noise. Use common labels only.

| [Pairs](wall.json) | Count | Flat z | Constant $b=0.1$ z | Growing z | Simultaneous 99% interval for constant $b$ |
|---|---:|---:|---:|---:|---:|
| Neutral | 13,736 | −0.26 | 36.50 | 22.32 | [−0.01291, 0.01378] |
| Check | 7,128 | −0.06 | 28.46 | 21.38 | [−0.01784, 0.01672] |

Use a two-sided cutoff of 3.8102 across 18 comparisons and four
questions. All eight neutral histories reject the growing example
individually. With a free constant gain multiply $a_t$ by the
same unknown number throughout a panel. Invert the contrasts
with weights $w$ and $tw/640$ separately, allowing 1% family
error across both weights, two profiles and 18 comparisons.
For growth on the check panel the gain intervals [1.613, 1.960]
and [2.256, 2.918] are disjoint. The neutral panel intervals
overlap. Each individual check history permits a gain in both
intervals. The pooled exclusion assumes a common gain across runs.

Under the repair law both meters observe the same electric mean
with fresh noise. That fact explains agreement with ratio one.
Assigning the second meter a radial response is the extra assumption
tested here. The growing metric still fits a test field when
both meters read boundary amplitude. The [source test](../wall_balance/SOURCE.md)
excludes both metrics if that scalar alone must supply the
anisotropic stress with this Robin rule. A calibrated ordinary normal
response or an independent affine beam slope would break this
ambiguity within this family.
