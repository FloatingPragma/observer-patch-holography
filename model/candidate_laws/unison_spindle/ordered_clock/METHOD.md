# What the two receivers can time

Receivers 0 and 319 compare settled records of the
[same two returns](../contact_echo/CROSSED.md). This is
a finite test of Spindle with Loom and a stopped control.
The final law remains open.

## 1 · What is in the interval?

Call a comparison a shared event when the two homes
match it by the contact and its visit number. Each home
orders its three comparisons, then its private close,
then the next three. An active close reads a hand and
resets it for either sign. Keep a distinct close at each
home. Impose no order between different closes merely
because their report labels agree or differ.

In the resulting partial order, a hand that starts at
a reset $u$ and ends at a reading $v$ gives an interval
$[u,v]$. Trace exchanges using the measured transactions.
Omit hands whose last reset is outside the records.
For two named comparisons $a,b$ keep only intervals
satisfying $a\preceq u\preceq v\preceq b$. Chain intervals
when the earlier reading precedes or equals the next reset.
This rule includes the final contact and the actual sign
reading. A final free turn alone does not suffice.

The [reader](order.py) finds reachability on the union of
the local orders. For each eligible hand it adds its weight
to the best chain ending by its reset. Processing readings
in increasing local report index is valid here. Every
complete hand between two closes needs at least one local
advance and every matched contact joins equal report
labels. No elapsed time enters. A [second calculation](check.py)
propagates the best value through the local comparisons,
saving each path at reset and extending it at readout.
It uses no reachability query.

## 2a · What does one hand measure?

With the opening differences and transaction words fixed,
calculate the port pulses and carries, preparation and
analyser as in the [station comparison](../contact_echo/INTERVALS.md).
Write $q$ for the probability of a positive sign with free
turns removed. Write $p$ for the repeat probability under
test and $\theta(p)=\arcsin\sqrt{p}$. Use the separation

$$
w(p,q)=|\theta(p)-\theta(q)|.
$$

This is an observable angle of two binary distributions.
It also bounds from below the sum of the free rotations
in pure-state ray distance on that hand. To see this,
resolve the final unit vectors along the positive answer
and its complement. The absolute overlap is at most
$\sqrt{pq}+\sqrt{(1-p)(1-q)}=\cos w$. Fixed pulses and
carries preserve ray distance. The triangle inequality
bounds the final distance by the accumulated motion from
the free rotations. This interpretation needs the specified
reset, transfer, analyser and pure hand model. The hand
can change home. The argument allows different rotations
on every segment.

### From repeats to a lower bound

For each chain keep all signs, with $k_i$ positives in
$n$ repeats. Assume independent detector draws conditional
on the settings and a common probability $p_i$ for each
sign over repeats. The active comparisons and resets here
do not depend on the sign outcomes. Give every sign its
own unknown probability. Use the native forecast $r_i$
to choose the chain and the direction, before inspecting
the fresh outcomes. A mistaken forecast can lose power.

For a single sign use the one-sided exact binomial limit
towards the predicted change. For a longer chain let

$$
\ell(p)=\sum_i \big[k_i\log p_i+(n-k_i)\log(1-p_i)\big].
$$

The likelihood ratio of the forecast to the true response
has expectation at most one under the latter, including
deterministic responses. With failure probability at most
$\alpha$, the true vector therefore satisfies
$\ell(p)\ge h=\ell(r)+\log\alpha$. For every $\lambda>0$,

$$
\sum_i w(p_i,q_i)\ \ge\
\frac{h-\sum_i\sup_{x\in[0,\pi/2]}
\{\ell_i(\sin^2 x)-\lambda |x-\theta(q_i)|\}}{\lambda}.
$$

The same event covers all slopes. The [calculation](bounds.py)
uses bisection. The log likelihood in $x$ is concave, with
derivative $2k_i/\tan x-2(n-k_i)\tan x$. Solve for slope
$\lambda$ on the right of the kink and $-\lambda$ on the
left, clipping the kink between these two roots. A tangent
at the numerical solution bounds the log likelihood above
on the whole interval. Subtract the penalty and check both
endpoints and the kink. Subtract a further $10^{-6}$ from
the numerator. Charge a $10^{-8}$ probability allowance
to the stopped calibration and to the one-sign binomial
limit. These are numerical checks in double precision.

## 2b · An order comparison without a common clock

Define $D(a,b)$ as the greatest sum of the true observable
angles over eligible chains from $a$ to $b$, allowing the
empty chain. A fixed chain gives a lower bound. If
$a\preceq b\preceq c$, any two eligible chains on the
neighbouring intervals concatenate. Therefore

$$
D(a,c)\ge D(a,b)+D(b,c).
$$

In particular, for two nested pairs $a\preceq b\preceq
c\preceq d$, the difference $D(a,d)-D(b,c)$ is at least
$D(a,b)+D(c,d)$. This uses the order, even when the best
chains take different routes. It would be invalid to
subtract two lower confidence limits to infer a difference.
Use the limits for the two outside segments instead.

If an effective description assigns ordered times $T$
on these comparisons and bounds each hand's angular
motion by $\Omega$ times its elapsed interval, every chain
sum is at most $\Omega(T(b)-T(a))$. Disjoint intervals
cannot use the same time twice. The same outside bounds
then apply to $\Omega$ times the difference of the two
durations by additivity. The [finite algebra](Ordered.lean)
checks both implications. The data alone supply no value
for $\Omega$. Extra turns, propagation along different paths
and processing delays remain possible. The angle sum measures
distinguishability with these instruments. Inferring a
proper time or range requires an independent comparison.
