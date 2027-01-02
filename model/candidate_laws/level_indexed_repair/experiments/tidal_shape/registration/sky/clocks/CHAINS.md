# What if neither clock is stationary?

**2a and 2b · OW-27 calibration · Level-indexed repair v0.1.**
The [six-purchase test](../../../../../openwave/clock_crossing/README.md)
already admits straight paths and waiting. Two **post-run** comparisons put
a price on keeping both observers on paths that maximize proper time.
They also give a lower bound on the variation of a shared time coordinate
when both instruments have a specified energy budget.

These are separate bounded Level 202 books at opening 1486.
No dates, grants or detector calibrations transfer from the
[600-unit sponsor trials](README.md). The final law remains open.

## What the two observers enclose

Use the unmarked records from the [registered menu](../../../../../openwave/clock_crossing/DESIGN.md).
Select setting 2 in A and setting 10 in B. These advance the initial door
by two places at 19 and 23 respectively. Concatenate all six purchases
in each book, retaining the original door numbers. Count issues from one.
A range $u[i,j]$ includes both endpoints. Each range ends before the next
starts by matched transfers. The full chain lies between the first and last
issues of its enclosing observer. Both intake priorities give the same
comparisons. The [reader](chains.py) checks these claims on the archived
bytes, independently of the endpoint search. Run `python -IBS chains.py`.

| Setting | At | Chain |
|---|---:|---|
| 2 A | 19 | 40[4,20] → 19[10,52] → 40[41,83] → 19[73,93] |
| 2 A | 40 | 40[1,20] → 19[10,52] → 40[41,83] → 19[73,91] |
| 10 B | 19 | 19[1,21] → 40[11,53] → 19[41,81] → 40[72,92] |
| 10 B | 40 | 40[1,2] → 19[5,21] → 40[11,53] → 19[41,81] → 40[72,94] |

The search kept pairs of accumulated costs on each possible ending issue.
It extended a path along either clock or across a witnessed comparison,
discarding a pair when another at that ending issue was at least as large
in both entries. The proof needs only the displayed witnesses. No claim
of optimality or independent forecasting follows from their selection.

## What changes with split funding?

In all 102 unmarked trials, 19 and 40 alternate one receipt and one issue,
starting with a receipt and ending with an issue. The controller buys six
times. In the split control each purchase gives 52 units each to 3 and 10.
In A and B it gives 104 to one of them in the specified order.

For **all 34 split controls**, assigning equal periods to issues at 19 and
40 works. The reader takes the midpoint of the feasible phase interval
in each trial and extends the dates strictly to all eight books.
For **all 68 ordered trials** even separate positive constant periods
and origins fail, by the [bracket test](README.md).
Here 40's issues are compared with 19's issues, retaining only
two-sided brackets. Each trial is tested on its own. No calendar has to
repeat between trials.

Thus a service driven by arrivals remains a serious alternative. The
controller can wait between cleared purchases without writing a duration
in either book. These records cannot give the two end instruments an
independent energy or elapsed time. The following comparison allows
irregular issue gaps throughout.

## Proper time without a shared rate

Use the [autonomous detector assumptions](../../../../../openwave/clock_crossing/ACTION.md)
separately at each end. In the units $C=2\pi\hbar/3$, a range of k gaps
costs k for $k\ge2$ by the [three-reading inequality](../TRIPLE.md).
One gap costs $3/4$ by the [two-reading bound](../../../../../openRSI/phase_marks/ENERGY.md).
Every consecutive triple has three distinct door readings, including the
two different doors to the collector. Without that resolution the proof changes.

Write $X_i=E_iT_i/C$ with mean excitation $E_i$ above the lower bound and
proper duration $T_i$ from first to last issue. Observer 19 makes 93 issues
in both cases. Observer 40 makes 93 in 2 A and **94** in 10 B.
For each setting let $(a,b)$ be the costs at 19 and 40 enclosed by 19,
and $(c,d)$ those enclosed by 40.

| Setting | a | b | c | d |
|---|---:|---:|---:|---:|
| 2 A | 62 | 58 | 60 | 61 |
| 10 B | 60 | 62 | 56 | 259/4 |

Let $D_i$ be the supremum of proper durations of causal paths between i's
endpoints divided by $T_i$, in a common geometry with the recorded causal
links. Use the same physical time unit on both paths. Concatenate each
listed sequence with causal connectors and discard the nonnegative time on
the connectors. This gives
$$
 D_{19}X_{19}\ge a+b E_{19}/E_{40},\qquad
 D_{40}X_{40}\ge d+c E_{40}/E_{19}.
$$
If both observers maximize proper time between their respective endpoints,
both D equal one. This requires more than local geodesic motion.
Then $(X_{19}-a)(X_{40}-d)\ge bc$.
Thus **at least one product must exceed 120 in 2 A and 121 in 10 B**,
as substitution shows. No static metric or constant clock conversion
was used. With both products at most 110 the same calculation instead
requires some $D_i>120/110$ or $D_i>121/110$ respectively.
A path longer than the observer's own is then required.

## A separate test of clock variation

Suppose a common scalar is nondecreasing along all transfers and has
proper derivatives bounded between positive $m_i$ and $M_i$ on each
observer's path. It need only be defined on the comparison region.
A range on 40 consumes at least $m_{40}$ times its proper length in this
coordinate. To contain it, 19 must spend at least that amount divided by
$M_{19}$ in proper time. The ordered ranges do not overlap. Keep the
costs on 19 itself unchanged and repeat in reverse. Multiplication yields
$$
 (X_{19}-a)(X_{40}-d)\ge bc\,\frac{m_{19}m_{40}}{M_{19}M_{40}}.
$$
This reproduces the same thresholds when the scalar has constant rates,
even different ones. With both products at most 110, the product of the
two maximum to minimum rate ratios must exceed 1.47 in 2 A and 1.53 in 10 B.

For example, take $J'=1/F^2$ in the [plane comparison](README.md#what-equal-receipt-periods-would-cost).
The bound on the log derivative of J along a timelike path now requires a
combined integrated acceleration magnitude above $\log(1.47)$ or
$\log(1.53)$ respectively, with light speed one. This needs neither a
monotone F nor uniform local gaps. Free observers in this plane would have
constant J rates. The proper-time and scalar tests are alternatives.

These budgets are hypothetical. Neither the energy, a common scalar nor
autonomy is measured here. In particular a controller can pay for a door
change. The stationary account remains viable without the additional
instrument assumptions. No gravitational clock shift has been detected.
