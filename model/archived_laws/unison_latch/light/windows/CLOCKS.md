# Which clock could identify curvature at the observer?

**Even perfect arrival times and clocks at every station on this
shell can leave the local Einstein component undetermined.** Here
is an explicit pair of alternatives for the [ordinary histories](SINGLE.md).
The example preserves all their timing data. It also preserves ideal
light returns, should those become available. It concerns geometry
before imposing any particular equation for matter.

## 2b · Keep every clock on the screen

Start with the static member of the proposed 3+1D family,

$$
 g=-d\tau^2+a^2(d\chi^2+\sin^2\chi\,d\Omega^2),\qquad
 a=T/6,\qquad\sin\chi_0=0.995=\rho.
$$

At the shell let $n=\partial_\tau$. Consider instead

$$
 \widetilde g=e^{2f}g,\qquad
 f(\tau,\chi)=\lambda(\tau)(\cos\chi-\cos\chi_0)^2.
$$

* The positive factor preserves the entire causal order and the
  paths of light. It also preserves a prescribed local speed
  relative to the static frame because local distances and times
  scale equally. Keep the response on the screen fixed.
* On the shell $f=df=0$. All station clocks, lengths along the
  shell and local accelerations of stationary instruments agree.
  The same appointment schedules remain allowed. No travelling
  proper duration through the interior has been measured here.
* On the same constant-$\tau$ slices, the interior volume is
  $4\pi a^3\int_0^{\chi_0}e^{3f}\sin^2\chi\,d\chi$.
  It increases strictly with $\lambda$. Thus increasing, constant
  and decreasing volumes can coexist with identical screen
  readings. This comparison specifies the slicing.

At the shell the only nonzero second derivative that can enter is
$k=f_{\chi\chi}$. In four dimensions at $df=0$, the change in the
Einstein tensor is $-2\nabla^2 f+2g\Box f$, where $\nabla^2 f$
denotes the Hessian. See [Dąbrowski, Garecki and Blaschke,
eq. II.16](https://arxiv.org/pdf/0806.2683#page=6).
Since $k=2\lambda\rho^2$,

$$
 X=a^2\widetilde G(n,n)=3-2k=3-4\lambda\rho^2 .
$$

Choosing $0$ or $3/(4\rho^2)$ for $\lambda$ gives 3 or 0 on
the same shell. Other values give either sign. This changes
the Einstein component even at the observer. It leaves the
[homogeneous bound](BOUNDS.md) intact within its hypotheses.
The deformed interior gives up homogeneity. The example assumes
no energy conditions or matter dynamics. A transport amplitude
independently known to couple to the interior metric could also
break this equivalence.

## One finite comparison that would break this ambiguity

Restrict to a static radial $f$ with $f(\chi_0)=f'(\chi_0)=0$.
Let observer 8 identify a stationary inner clock independently.
A prompt radial light return in proper duration $2ah$ calibrates
its offset $h$ in this chart. Two pulses sent one period apart
reach the inner clock separated by $T e^{f(\chi_0-h)}$ of its
proper time. Require matching clocks and negligible or bounded
turnaround error. No absolute synchronization is needed.

For measured log ratio $r$ within $e$ of the true value, known
$h>0$ and $|f'''|\le M$ on that path, Taylor's theorem gives

$$
 \left| X-\left(3-\frac{4r}{h^2}\right)\right|
 \le \frac{4e}{h^2}+\frac{2Mh}{3}.
$$

Use an interval for $h$ if the range has error. The finite
[Lean inequality](Composition.lean) takes the geometric identity,
Taylor error and reading error as hypotheses. For the two explicit
static examples and $h=0.25$, the clock ratios would be 1 and
1.04577. The corresponding light return would take only $T/12$,
below a whole origin period. This is an apparatus requirement.
Latch has supplied neither that independently ranged clock nor
the required precision. This one comparison would constrain a
single component within a restricted family. A universal source
law still needs a [matched area and entropy comparison](../../crossing/CENTRE.md).

## Why seek another observable?

[Surya's review of causal sets](https://arxiv.org/abs/1903.11544)
motivates asking which volume a count measures. The appointment
order is a measured dependency order. Its density per unit proper
volume is unknown. [Engelhardt and Horowitz](https://arxiv.org/abs/1605.01070)
recover conformal data from cuts of light cones in holography.
[Hintz and Uhlmann](https://arxiv.org/abs/1705.01215) use boundary
observations of light from interior sources under geometric
conditions. We have neither a calibrated family of such sources
nor an identification of the first loop response with light.
The conformal freedom above persists even if both become available
as timing data alone. [Jacobson's equilibrium argument](https://arxiv.org/abs/1505.04753)
brings in a further fixed-volume entropy hypothesis. No stationarity
or stress measurement follows from the timing fit.

## What would a measured entropy gain predict?

For a pair of nearby static preparations keep $a,\chi_0,h$ and
the reference curvature fixed. Take the **difference** of the
clock comparison between preparations. At observer 8 take a small
geodesic ball of equal proper volume in both. Its boundary area
change $u$ concerns that ball, distinct from the area of the whole
screen. Use $K=4\pi\ell^4/(15a^2)$ from the [OPH small-ball
lemma](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2535).
Here $\ell$ is the equal-volume reference radius. Let $x=\Delta X$,
$d=h^2$ and now let $r$ denote the measured **change** in log
clock ratio.

Suppose the same preparation provides a lower bound $s$ on the
interior entropy gain and a positive area coefficient $\eta$.
The following one-sided premises suffice.

| Origin | Required bound |
| --- | --- |
| Shared budget at equal volume | $s+\eta u\le E$ |
| Small-ball geometry including the remainder | $-(u+Kx)\le q$ |
| Ranged clock including the Taylor and reading errors | $dx+4r\le p$ |

For example $p=4e+2Mh^3/3$ with $e,M$ bounding errors and derivatives
for the difference. Combining these bounds gives

$$
 d s>d(E+\eta q)+\eta K p \quad\Longrightarrow\quad r<0 .
$$

**The inner clock should record less time between corresponding
pulses from 8.** [entropy_clock](Composition.lean) checks this
finite implication. The sign depends on the static radial family,
its common calibration and an independently established entropy
and area bound. A larger number of visits alone supplies none of
these. The law would need to provide the same comparison under
controlled changes of the source. The implication does not require
detecting a tiny final effect again once all its premises hold.

The smoothness bound matters. At finitely many other fixed radii
$\chi_i$, put $y=\cos\chi-\cos\chi_0$ and $y_i=\cos\chi_i-\cos\chi_0$.
Adding $\lambda y^2\prod_i(1-y/y_i)^2$ to $f$ leaves every one of
those clock readings unchanged, yet shifts its second derivative
at the shell by $2\lambda\rho^2$. An uncontrolled interpolation of
a few clocks cannot determine curvature.
