# Can a different zero explain the changing dipole magnitude?

**2a · 2b.** On L3-1573003, no static choice of zero makes the
inferred dipole cost nearly constant at the tested tolerance.
The other two histories are inconclusive. This retrospective
check keeps the dipole calibration and noise model of the
[late comparison](LATE.md). It allows an arbitrary fixed offset
on every seam and does not require a unit response or even a
proportional response to the recorded changes of load.

[Measurements](late_view/hashes.json) · [Calculation](free_zero.py)
· [Results](free_zero.json) · [Checks](test_free_zero.py)

## What changes?

Home 0 at seal compares the three dipole components of the opening
averages following closes 22 through the penultimate close. Home
1279 checks the same [complete deliveries](LATE_PLAN.md). Write
labels use $\pi/(6\log 3)$ per active write at each origin. Their
alignment selects the comparison. Each settlement is assessed
separately.

Conditional on the recorded trajectory, let
$Y_i=\mu_i+\epsilon_i$ for these projected readings, with independent
$N(0,3I_3)$ errors. Under the specified instrument the opening
average errors are independent of the differences that choose the
offer directions and pulses. Separate closing errors inform subsequent
priorities. The projected dipole basis is fixed, so arbitrary static
seam offsets amount to an unknown three-vector. Let $c$ be any
candidate zero, $a_i=\|\mu_i-c\|^2$ and
$\operatorname{range}(a)=\max_i a_i-\min_i a_i$.

Test whether **some** $c$ gives range at most $\delta=0.1$.
The corresponding dipole cost tolerance is $\delta/12=1/120$
in the [electrical convention](../passage/WORK.md). A changing
direction alone could produce a large time-centred signal while
keeping this cost constant. The test below allows this possibility.

| Start | Closes | Count | Lower statistic | Noise tail bound | Three-start bound |
|---|---|---:|---:|---:|---:|
| 1573001 | 22–621 | 600 | 2.790 | 1 | 1 |
| 1573002 | 22–74 | 53 | 0.189 | 1 | 1 |
| 1573003 | 22–1399 | 1,378 | 7.102 | 0.000628 | 0.003383 |

For the third history the result supports a difference exceeding
$1/120$ between at least two dipole costs for every static zero.
Which closes attain the extremes can depend on the zero. The
result specifies neither their ordering nor the sign of an
early-to-late trend. A changing offset or gain is a different
instrument. A larger or changing dipole contribution does not by
itself prove a change of total energy, curvature or gravity.

## A statistic uniform in the unknown centre

Use $n$ closes. Let $x_i$ be the three-component prediction from
the load changes only. Take four orthonormal columns $C$ spanning
the centred columns of $[x,\|x\|^2]$, with the square taken by row.
Only this choice of contrasts uses $x$. Put $U_i=Y_i-\bar Y$ and
define the four by four matrix

$$
M=C^\top [\,\|U\|^2,\,-2U\,].
$$

For $d=c-\bar Y$ and $v=(1,d)^\top$, the constant term cancels.
Writing $Z_i=\|Y_i-c\|^2$, we have $Mv=C^\top Z$ and
$E Z_i=a_i+9$. Under the proposed range bound,

$$
\|C^\top E Z\|\le \sqrt n\,\delta/2
$$

by subtracting the middle of the interval containing the $a_i$.
For the independent noises put
$V=\max_i\operatorname{Var}(Z_i)=54+12\max_i a_i$.

Two auxiliary events each have failure probability at most
$\alpha=0.00025$. They need not be independent.

* Bound $n^{-1}\sum_i\|\mu_i-\bar\mu\|^2$ above by $P$ using
  the time-centred noncentral chi-square interval. The statistic
  $\sum_i\|U_i\|^2/3$ has $3(n-1)$ degrees of freedom and
  noncentrality $\sum_i\|\mu_i-\bar\mu\|^2/3$. Invert its lower
  tail at $\alpha$. Thus $P$ is **twelve times** the upper
  endpoint of the earlier centred mean cost.
* Bound $\|\bar Y-\bar\mu\|$ by
  $b=\sqrt{3\chi^2_{3,1-\alpha}/n}$ from the three mean errors.

The maximum $a_i$ is at most its mean plus $\delta$. On these
events that mean is at most $P+(\|d\|+b)^2$. Let

$$
A=54+12(P+\delta+b^2),\qquad
H=(1+b\sqrt{12/A})\,\operatorname{diag}(A,12,12,12).
$$

The arithmetic-geometric mean inequality gives
$24b\|d\|\le b\sqrt{12/A}(A+12\|d\|^2)$, hence $V\le v^\top H v$.
As $V\ge54$, the norm of the standardized contrast noise satisfies

$$
\left\|\frac{C^\top (Z-E Z)}{\sqrt V}\right\|
\ge \sigma_{\min}(M H^{-1/2})-\frac{\sqrt n\,\delta}{2\sqrt{54}}.
$$

Take the positive part of this right side as the statistic. The
same lower bound holds for every centre on the auxiliary events.
If the null holds, one deterministic population centre witnessing it
can be fixed before drawing the noise. No search over observed centres
or additional tail allowance for centres is needed.

## A direction-independent noise bound

Write $W=C^\top(Z-E Z)/\sqrt V$ and
$L=\max_i\|C_{i,:}\|$. For a unit four-vector $u$, the weights
$w=Cu$ have unit norm and $|w_i|\le L$. From
$Z_i/3\sim\chi^2_3(a_i/3)$, for $6|h|<1$,

$$
\log E e^{h(Z_i-E Z_i)}
=-\tfrac32[\log(1-6h)+6h]+\frac{6a_i h^2}{1-6h}
\le \frac{(54+12a_i)h^2}{2(1-6|h|)} .
$$

Use $h=t w_i/\sqrt V$ and sum. At the fixed tilt $t=5/2$ this
bounds $\log E e^{t u^\top W}$ by
$t^2/[2(1-6Lt/\sqrt{54})]$. If $6Lt\ge\sqrt{54}$ return the
trivial probability bound one, as on the second history.

Average over uniform directions $u$ on the unit three-sphere in
four **contrast coordinates**. This integration has no physical
dimension interpretation. The first coordinate has density
$2\sqrt{1-x^2}/\pi$ on $[-1,1]$. Its even moments give the
positive series below. Dropping all terms after $k=14$ gives a
lower bound on the directional average at $\|W\|\ge z$. Markov's
inequality then gives

$$
\Pr(\|W\|\ge z)\le
\frac{\exp\!\left[t^2/(2(1-6Lt/\sqrt{54}))\right]}
{\displaystyle\sum_{k=0}^{14}\frac{(t^2 z^2/4)^k}{k!(k+1)!}}.
$$

This is one tail event. Different permissible tilts give analytic
bounds on that same event, so even the infimum of those bounds
would require no extra trials factor. The script uses only $5/2$.
For $z\ge7.10$ and $L\le0.227$ the bound is below 0.000635
by a [rational check](test_free_zero.py) of the exponential and
finite sum. Adding the two auxiliary allowances and applying a
union bound across three starts gives at most
$3(0.000635+2\alpha)=0.003405$.

## Numerical and statistical limits

The script adds $10^{-6}$ to $P,b,L$ and subtracts it from the
smallest singular value. This is a numerical guard. On 1573003
the lower statistic is 7.101974 without the guard, 7.101971 with it
and 7.101727 with a guard of $10^{-4}$. The proof of the analytic
inequalities assumes exact arithmetic. The singular-value and
chi-square evaluations have independent checks but no formal
roundoff enclosure.

At $\delta=0,0.05,0.1,0.2,0.25,0.5$ the three-start bounds on
1573003 are respectively 0.00251, 0.00288, 0.00338, 0.00501,
0.00629 and 0.02391. These are sensitivity checks on the same
records. The stated bounds apply to this specified statistic and
instrument. The contrast design and the 0.1 example were developed
after inspecting the records. The calculation has no allowance for
unreported alternative analyses and is not a fresh replication.

The [reader](free_zero.py) checks the pinned late export, both
receiver seals in the booking, the report hashes and all window
lengths. It reads only predictions and opening projections from
the export. To reconstruct it from the full deliveries see
[the late comparison](LATE.md). From the repository root run

~~~sh
python -m model.candidate_laws.unison_thread.compass.free_zero
python -m pytest -q model/candidate_laws/unison_thread/compass/test_free_zero.py
~~~
