# Can the private hand keep interval time?

**2a and 2b · Clock compatibility on the unforced Unison Arc spheres.**
On all four level 4 histories the hands change too little across the
window for one unaliased clock of constant frequency in interval time,
with the optical calibration below. Allow a fresh placement and gain on
each history. The longer comparison also allows any interval width less
than a full turn. This tests a proposed identification of instruments.
The [modular identity](../../INTERVAL.md) concerns a field algebra and
requires no such identification. The final law has not been found.

Use all the [no-pulse settlements](README.md) with their original
manifest checks. Home 0 and the last home compare matched origin
reports after delivery. Each [result](width.json) identifies the
unforced run manifest and both homes. These are exploratory tests
of published data. The [pulse comparison](../../STANDARD.md) uses
a different preparation and a particular clock placement.

## What the pin measures

Let $a=mh$ be the [pin drift](DRIFT.md) per active write. Form the
vector of all corner rates, taking each shared report once. From
the second write project the change of pin readings and the current
rates onto the unit vector along the **previous** rate vector. Use
the first basis vector at zero. The same cancellation gives independent
normal residuals for the true $a$ with variance
$2/s+m^2s/2+a^2/(2s)$, conditional on allocation. The pin multiplies
the drift disturbance by $m$. Invert the Student
test on the entire history to obtain a lower limit $a_-$, taking
zero if the positive slope has no useful lower bound.

Use a uniform optical step $\delta$ in radians per active write.
The [round calibration](../../law.py) assigns
$m=\sqrt{3/2}/(2R)$ and angular speed $\sqrt{3/2}/R$ per unit of
drift. Then $\delta=2a$. The discrete double angle
$4\arcsin(a/2)$ also satisfies $\delta\ge2a$. Only the lower bound
$\delta\ge2a_-$ enters. This conversion is a hypothesis.
The signs alone give an upper limit on the step compatible with
the proposed clock, independent of the pin conversion.

## The necessary change of rate

Assume the matched stations use a common interval coordinate $x$ with
midpoint $c$ and half width $0<d<\pi$ on the optical cylinder.
A constant positive hand frequency in $x$ gives phase increments
proportional to the integrals of

$$
 f(\eta-c)=\frac{\sin d}{\cos(\eta-c)-\cos d},\qquad |\eta-c|<d .
$$

Assume the gain, interval and optical step are common on the tested
stations and window. The observations determine neither the position
of $c$ nor the gain. This is the common clock hypothesis used for
the comoving interpretation. A different gain at each station would
need a separate comparison.

Let $n=2^L$. Use the first $2kn$ consecutive gaps starting at write 1,
including write $2kn+1$. The first and last $n/2$ gaps form the wings.
The central $n$ gaps form the middle. Require $n\ge2$ and a complete
window. Take $k=3$ for the width $\pi$ of the de Sitter proposal and
$k=5$ for free width. Place the optical origin at the window midpoint.
Put $b=n\delta/2$, $r=(k-1/2)n\delta$.

In the wing farther from $c$, **every** increment is at least
$R$ times **every** middle increment, where

$$
 R=\frac{\cos b + q}{\cos r + q},\qquad
 q=0\ \text{for width }\pi,\quad q=1\ \text{for free width}.
$$

Indeed all points in that wing have distance at least $|c|+r$
from $c$ and all middle distances are at most $|c|+b$.
The increments integrate over equal lengths. The ratio
$f(|c|+r)/f(|c|+b)$ is smallest at $|c|=0$ because
$(\log f)''=(1-\cos d\cos u)/(\cos u-\cos d)^2>0$.
For free width the ratio at zero decreases as $-\cos d$ increases
to 1. This proves the bound for every allowed placement and gain.
The ratio increases with $\delta$ on its domain by the same convexity.
Fitting the entire window inside the interval also requires
$kn\delta<d$.

## How to reject a whole range of clocks

Use only private reads with an actual read at the preceding write
at that home. The reset is thus known. Each sign follows a single
increment. Condition on the allocations and triggers. Assume fresh
independent sign draws with the [specified axes](../../../SPEC.md).
At even homes the plus probability at phase $u$ is $(1+\cos u)/2$,
decreasing on $[0,\pi]$. For a separate detector check use odd homes
with $(1-\sin u)/2$ on $[0,\pi/2]$. These are restrictions on
unresolved turns. The phase can vary between observations.

For $j$ plus signs among $N$ in one bin, take the exact one-sided
binomial limits $p_-,p_+$ at tail risk $\alpha$.
Invert the probability function on its branch. Its inverse at $p_+$
is a lower bound on the **largest** increment, and at $p_-$ an
upper bound on the **smallest**. For the odd axis use zero phase for
a probability limit above one half. An empty bin uses the full branch.

To verify coverage, couple each sign by an independent uniform draw.
The number of plus signs lies between binomial counts with the smallest
and largest success probabilities in that bin. Thus $p_-$ bounds the
largest probability from below and $p_+$ bounds the smallest from
above, even when the probabilities differ. Neither bound estimates
the average phase.

Write $L_m$ for the middle lower bound and $U$ for the larger of
the two wing upper bounds. The rate inequality requires $R L_m\le U$.
The [reader](width.py) solves this monotone inequality for the greatest
step left by this test, also imposing the window length bound.
These are necessary conditions. Satisfaction does not establish a fit.
For a constant phase the three bin intervals must intersect.

Allow $\alpha=0.05/(25\cdot20)$ for each tail or pin interval.
There are two tails in three bins for two windows on two axes and one
pin interval per run. A union bound gives simultaneous coverage of
at least 95% for this family under the stated assumptions. Shared
data between windows require no additional independence. The tests
include a [direct integration check](test_local.py) at displaced
origins, small widths and widths near a full turn.

## Results with the pin calibration

The table gives radians per matched active write on level 4.
Round lower limits down and upper limits up. Each comparison fails
when its upper limit is below the pin lower limit.

| Seed | Pin lower | Width $\pi$, even | Width $\pi$, odd | Free width, even | Free width, odd |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1805 | 0.02983 | 0.02622 | 0.02659 | 0.02231 | 0.02187 |
| 2805 | 0.02996 | 0.02357 | 0.02641 | 0.02098 | 0.02149 |
| 3805 | 0.03025 | 0.02573 | 0.02651 | 0.02055 | 0.02381 |
| 41005 | 0.02984 | 0.02155 | 0.02319 | 0.02180 | 0.02129 |

For example, on seed 1805 with width $\pi$ the even homes give
986 plus signs out of 1,059 middle reads. At least one middle angle
is at least 0.4198 radians at this resolution. The wing counts are
2,401 out of 2,579 and 349 out of 385. Each wing has at least one
angle below 0.8236. The optical lower limit requires a ratio above
2.63, which would take every angle in one wing above 1.10.

The discrepancy also bounds how much a variable hand gain would have
to change. For maximum and minimum positive gain $G_+,G_-$ on the
window, the rate argument replaces $R$ by $R G_-/G_+$. Thus
$G_+/G_-\ge R L_m/U$ at the optical lower limit. Across all four
level 4 records and both axes this requires at least a factor 1.30
on the 96-gap width-$\pi$ comparison and 1.98 on the 160-gap
free-width comparison. The windows differ. These bounds do not
construct such a clock.

For L3-41004 only the odd detector on the longer comparison separates
the limits, 0.05873 against 0.05361. The other available comparisons
below level 4 leave the hypotheses tied. Seven records lack a full
window or have $n<2$. The three-bin intersections admit the programmed
constant phase $\pi/6$ in every tested case.

## What if drift and restoring gains differ?

**2b · Arc levels 2 to 4.** Replace the pin calibration by a test of
the optical step against the inferred uniform turn $\omega$. Use the
[comparison without the round chart](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/RESTORING.md)
on the same Arc deliveries. Take its spread restriction and common
within-level gains. The [homogeneous response](RESTORING.md) gives
$2\sin(\omega/2)=\sqrt{ab}$ for drift $a$ and restoring gain $b$.
Ask whether the optical step satisfies

$$
\delta \ge 4\sin(\omega/2)=2\sqrt{ab}.
$$

This is a proposed calibration. It includes a step of twice the
uniform turn. It also recovers the earlier lower bound for $b=a$
at the parameter level. The observers can bound the ratio
$\delta/\sqrt{ab}$ without making this identification.

At level 4 the lower limit on $\sqrt{ab}$ is 0.01156. The two
columns below divide the free-width upper limits by that lower
bound using unrounded inputs. Entries round up.

| Seed | Even upper ratio | Odd upper ratio |
| --- | --- | --- |
| 1805 | 1.929 | 1.891 |
| 2805 | 1.814 | 1.858 |
| 3805 | 1.777 | 2.058 |
| 41005 | 1.885 | 1.841 |

Thus every even comparison still excludes a ratio of two. The odd
comparison on 3805 and all comparisons at levels 2 and 3 allow it.
These results use only the free-width window. For this calculation
use five risks of $0.05/35$ per level on three levels and twelve sign
tails of 0.0001 per history on twelve histories. The union bound gives
at least 96.4% simultaneous coverage with the stated assumptions.
The [calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/test_weave_restoring.py)
checks receiver pairs and record digests before taking ratios.
The earlier result using the pin calibration retains its own scope.

The optical conversion, unaliased hand branch and common frequency are essential
premises. Different clock couplings, moving stations, a time-dependent
optical conversion and a response to a transported standard require
their own predictions. These records exclude the stated use of the
private hand. They do not exclude a de Sitter description by another
instrument. No proper duration or rest energy follows.
