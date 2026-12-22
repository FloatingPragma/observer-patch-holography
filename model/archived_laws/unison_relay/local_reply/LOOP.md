# A fourth journey tests the clock offsets

**The fit fails on a trip between the two neighbours.** The
[three-trip fit](BALL.md) at radius 0.1 predicts 0.012116 extra
periods. The new comparison permits at most 0.000004592. Even
allowing different offsets for every home, the planned bound
requires $R<0.00610$. Repeating the inequality within that range
gives $R<0.003235$. These are necessary bounds in one family.
There is no inferred physical radius.

[Plan](LOOP_PLAN.md) · [Driver](loop_runs.py) · [Records](loop.npz) ·
[Receipts](loop_receipts.json) · [Reader](clock.py) ·
[Bounds](clock.json) · [Controls](test_clock.py)

## 1 and 2a · Which interval does the detector measure?

The first five closes of the tracked hand are at 1, 0, 5, 0, 1.
Between 0 and 5 it passes through 1 in each direction within a
write. Compare the earlier route with closes at 1, 0, 1, 1, 1.
The [opposed readings at home 9](BALL.md) change in both phases.
The measured rotation difference is within ±0.000004592 nominal
periods in the three-period search.

In the [static ball](BALL.md) assign each home a fixed face centre
and fixed offset $b_i$ such that its close $n$ is represented at
$t=n+b_i$. This is a hypothesis about wall clocks in an effective
description. It imposes no origin on the repair process. Assume
identical preparation and common duration outside the compared
segments, including the final delivery to the detector. Require
maximizing timelike legs between consecutive distinct closes on
the short journeys, wall time while waiting and no additional
clock shift at a turn. The far trip can use any causal path.

The first 1 to 0 leg agrees. The return 0 to 1 is translated by
two wall periods, so its endpoint times differ by the same amount
on both runs. Stationarity and maximality give the same duration.
Thus the difference is the proper duration of **0 to 5 and back
minus two**. It lies between −2 and 0.08. There is no unresolved
winding in the search. The earlier comparisons to waiting give
the same precision on trips 1 to 0 and 1 to 5, and ±0.000006869
on the far trip to 12. All are controlled comparisons on separately
settled histories.

## 2b · Why a change of offsets cannot rescue a large radius

Set $b_1=0$. Each of $b_0,b_5,b_5-b_0$ must have magnitude below
one for both directions to be causal between distinct points.
If either neighbour has absolute offset at most 0.6, each leg to
that neighbour lasts at least 0.4 in wall time. Otherwise the two
offsets must have the same sign and their difference is below 0.4.
Each leg between 0 and 5 then lasts at least 0.6. This is the
additional comparison the original three trips lacked.

The following calculation uses only a trial curve and an upper
bound. Numerical geodesics are illustrations. Use the centre
cosines from the [bearing chart](../watch/PATCH.md), checked in
[the reader](clock.py) against the exact regular realization.
They are $\sqrt5/3$ for 1 with 0 or 5, $1/3$ for 0 with 5 and
$-1$ for 1 with 12.

### Quadratic bound

Let $u=R^2$ and choose a comparison parameter $k_0>0$. Put
$\lambda=\sqrt{2k_0}$, $e=k_0 r^2+|v|^2/2$. At $k_0$, the
integrand $L=N\sqrt{1-|v|^2}$ satisfies the exact identity

$$
 1+k_0u-e-L=(N-1)e+
 \frac{N |v|^4}{2(1+\sqrt{1-|v|^2})^2}.
$$

The minimum of $\int_0^T e\,dt$ between the endpoints is $u f_c(T)$
where $c$ is their central cosine and

$$
 f_c(T)=\lambda\frac{\cosh(\lambda T)-c}{\sinh(\lambda T)}.
$$

Indeed the unique minimizer satisfies $\ddot x=\lambda^2 x$.
Its weights on the two endpoints are $\sinh(\lambda(T-t))$ and
$\sinh(\lambda t)$ divided by $\sinh(\lambda T)$. They sum to at
most one. Integrating $(x\cdot v)'=2e$ gives the expression above.
This auxiliary minimizer is never substituted for a repair history.

**Low branch.** If $k\le k_0$, the lapse is bounded above by that
at $k_0$. For $c\le0$, $f_c$ is convex in positive $T$ since
both $\coth$ and $\operatorname{csch}$ are convex there. Apply
the bound to the two far legs, whose times sum to two. The
opposite trip loses at least
$2u[\lambda\coth(\lambda/2)-k_0]$ even at unequal times.

**High branch.** If $k\ge k_0$, take the quadratic minimizers
at $k_0$ as trial paths for the selected short pair. Both legs
have $c\ge \exp(-\lambda T)$ for the times above and the two
choices of $k_0$ below. Hence $f_c(T)\le\lambda$. Their conserved
quantity is

$$
 \frac{|v|^2-\lambda^2 r^2}{2u}
 =\lambda^2\frac{1-c\cosh(\lambda T)}{\sinh^2(\lambda T)}
 \le 1/T^2 .
$$

If $R\le R_0$, then $|v|^2\le 18R_0^2=V<1$. Using
$|v|^2\le2e$, the right side of the exact identity is at most
$De$ for

$$
 D=k_0R_0^2+\frac{(1+k_0R_0^2)V}{(1+\sqrt{1-V})^2}.
$$

The maximizing short round trip must therefore gain at least
$2u[k_0-\lambda(1+D)]$. Only one of the three pairs needs to
meet the time bound. The observed tolerance applies to each.

| Calculation | $R_0$ | $k_0$ | Minimum far loss divided by $2u$ | Minimum short gain divided by $2u$ | Necessary upper bound on $R$ |
|---|---:|---:|---:|---:|---:|
| Planned | 0.1 | 2.75 | 0.092313 | 0.220845 | 0.006100 |
| Subsequent refinement | 0.0061 | 2.42 | 0.328285 | 0.219433 | 0.003235 |

Coefficients round down. The [128-bit interval calculation](clock.json)
uses full precision and rounds the bounds out. The second line
uses the first one and a new split at $\lambda=2.2$. It adds no
observations. The [illustrative fit](BALL.md) gives the neighbours
the same offset and so gives the added pair unit leg times. It
violates the measured bound by a factor over 2,600 at $R=0.1$.

[Offset.lean](Offset.lean) checks the choice of pair and the
two implications to the radius using only the rounded numbers
printed here. Its inputs are the three causal offset inequalities,
the four one-sided bounds on the readings and the low and high
estimates at each split. The geometric interpretation, variational
estimates and their numerical enclosures are separate arguments.

### What survives?

If the exact full-turn instrument of [the ideal law](BALL.md) is
also identified with an ideal proper clock, all five cosines are
exactly zero. Distinct zeros are separated by six nominal periods,
outside these difference ranges. Both strict inequalities then
exclude **every** positive radius in this family. The finite sign
brackets alone give only the two numerical bounds above.

There is no evidence here that forcing the comparisons leaves
the transported hand in free motion. A different physical clock,
forced paths, varying wall rates, a different metric or shifting
station positions could evade the inference. The [position test](ANGLES.md)
relaxes station locations with stronger conditions on timing.
Neither test alone relaxes everything. A discriminating next
measurement is a comparison of the accumulated hand rotation on
released motion with an independently calibrated stationary clock
and a path identified from the same delivered contacts. A free
turn inserted once per write has no independent range sensitivity
in this full-turn apparatus.
