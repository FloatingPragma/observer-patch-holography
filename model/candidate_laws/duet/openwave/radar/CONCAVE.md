# Which neutral arrival clocks could give inverse-range work?

**Every increasing concave score of the first arrival time fails
the same four work comparisons.** If observers insist on interpreting
each interval by inverse range, the inferred strength grows strictly
with range. This occurs with one fixed interaction.

[Exact calculation](concave.py) · [Neutral record](../row_04/reserve_pulse.json.gz)
· [Arrival and work calculations](../calorimeter/chart.json) · Duet L0

## 2a · Distinct preparations on the same contacts

For the [neutral clock](../HOLDER_RATE.md) use singles, blank
edges, upper hands and one spare half. Each holder counts all its
ready answers after receipt through payment, including a ready
answer if another participant waits. Start the first holder at
zero. Sum these intervals until the first receipt at the target.
Call the result $T_i$ for a start $i$ contacts away and put
$T_0=0$. Include all routes and delays. No censoring, restriction
to shortest paths or timing by an external scheduler enters.

Separately use the [guided writer](../writer/README.md) from 2
to 0 on a loop-erased free list. Read signed work with the reversed
probe comparison immediately after cancellation, before face
repair. The checker sums all 589 simple lists with their rooted
tree weights. The following oriented contacts cross successive
shells about 0. Each stays at equal contact distance from 2, so
any radial contribution from 2 cancels.

| Shells | Probe | Mean work $D_i$ | Strength from mean time | Strength from discount |
|---|---|---:|---:|---:|
| 1 to 2 | 6→15 | 8/60 | 2.850 | 0.426 |
| 2 to 3 | 5→19 | 5/60 | 4.800 | 0.998 |
| 3 to 4 | 8→18 | 2/60 | 6.044 | 1.583 |
| 4 to 5 | 14→13 | 1/60 | 6.611 | 2.035 |

The two columns use $R_i=E[f(T_i)]$ with $f(t)=\kappa t$ and
$f(t)=1-(1+\kappa)^{-t}$ respectively. Compare trends within a
column. The units differ. These are finite predictions. The
[nine archived launches](../calorimeter/CHART.md) do not resolve
the last two shell means.

## 1 · Why the sign is fixed

Each neighbour gets the half with probability
$\kappa=2\exp[(\sqrt5-3)/32]/165$ per current holder tick.
The remaining probability stays in place. Upper hands preserve
these rates after any earlier records. From the recorded contacts
the shell sizes $n_i$ and the inward and outward neighbour counts
$a_i,b_i$ are, starting at zero,

$$
n=(1,3,6,6,3,1),\quad a=(0,1,1,1,2,3),\quad b=(3,2,1,1,1,0).
$$

These counts hold for every centre. The shell process is Markov
and skips no shell. From any position a prescribed inward route
succeeds within five ticks with probability at least $\kappa^5$,
so all polynomial moments exist. For any finite nondecreasing
concave score on integer ticks set
$u_i=E[f(T_i)-f(T_i-1)]/\kappa$ for $i\ge1$.
Such scores grow at most linearly. To reach the target from
$i+1$ the half must first reach shell $i$. After that stopping
time its remaining count has law $T_i$. Thus $T_{i+1}$ dominates
$T_i$ and the decreasing increments of $f$ give $u_{i+1}\le u_i$.

Condition on the first tick to compute $E[f(T_i-1)]$. Subtract
from $R_i$ and use $n_i a_i=n_{i-1} b_{i-1}$. With
$\Delta R_i=R_i-R_{i-1}$ this yields

$$
a_i\Delta R_i-b_i\Delta R_{i+1}=u_i,\qquad
n_i a_i\Delta R_i=\sum_{j=i}^5 n_j u_j .
$$

The outward term vanishes at 5. For the scaled mean clock $u_i=1$,
and its four outer increments are exactly $20D_i$, indexing $D_i$
by the starting shell. Therefore

$$
\frac{\Delta R_{i+1}}{D_i}
=20\frac{\sum_{j>i}n_j u_j}{\sum_{j>i} n_j}
$$

is nonincreasing for $i=1,\ldots,4$. A tied adjacent range cannot
explain positive work. For strictly increasing positive ranges the
strength required by inverse range is

$$
\alpha_i=\frac{D_i}{1/R_i-1/R_{i+1}}
=\frac{R_iR_{i+1}}{\Delta R_{i+1}/D_i}.
$$

The numerator grows strictly. One positive strength therefore fails.

## 2b · Controls and limits

The convex score $\kappa^2 t(t+1)/2$ reverses the slope ordering.
It still fails constant strength. An unrestricted transformation
of the scaled mean $m_i$ can fit perfectly. Take
$R_i=1/(1-m_i/20)$ at nonzero distance. All four strengths become
one by construction. This gives no independent calibration.

The exclusion covers a common score averaged over neutral first
arrivals, including truncated times and fractional powers up to
one. A nonlinear function of a measured mean, other signals and
other prescriptions for static work require separate tests.
For OW-20 and OW-23 the apparent scale dependence alone establishes
neither a physical electric coupling nor intrinsic running.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.concave
~~~
