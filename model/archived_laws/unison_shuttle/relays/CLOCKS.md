# How fast must a signal be?

**One edge step per active write is too slow** for a stationary
reading of Shuttle's full response. Each of five settlements
requires at least 2.5 steps, even with a different clock origin
for every edge. This is a bound on a proposed timing rule.
The observations supply no universal light speed.

## 2a · A check using two records

On 1020040 the [first choice](README.md) at edge 1808 on label
546 changes the gain at 1806 in the finite split table. In the
reverse direction the choice at 1806 on label 2568 changes the
gain at 1808. These edges are three steps apart if one step
joins edges sharing a corner. Give each choice a full active
interval to reach the closing report. Put station $i$'s offset
at $b_i$ in units of one such interval, $\pi/(6\log 3)$ on the
origin clock. For a stationary distance $D$ and speed limit $v$
every such dependence would require

$$
D_{ij}\le v(1+b_j-b_i).
$$

Adding these two inequalities gives $6\le 2v$. The two labels
are far apart. We are combining constraints on the same fixed
clocks, without claiming that a signal went out and back in
two intervals. The [test plan](CLOCK_PLAN.md) grants equal rates
and treats each choice as localized at its own edge. The
directed links use [finite sensitivities](Influence.lean) at
the delivered inputs. The noisy meter tests resolve groups.

## 2b · Allow every fixed offset

Here are the minima over all offsets, with the aligned edge
limit for comparison. An arc or chord uses a supplied unit
sphere with the edge midpoint or face centre normalized to unit
radius. Round distances are in radii per interval, rounded to
four decimals. The home comparison uses [unbroken charge
identities](../journeys/README.md) between consecutive closes.
Each column optimizes separately.

| Start | Directed edge pairs | Steps | Aligned steps | Edge chord | Edge arc | Home chord | Home arc |
|---|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 20,102 | 3 | 4 | 0.3421 | 0.3438 | 0.3775 | 0.3801 |
| 818010 | 8,525 | 2.5 | 4 | 0.2749 | 0.2758 | 0.2921 | 0.2935 |
| 919006 | 14,414 | 3 | 4 | 0.3161 | 0.3177 | 0.3118 | 0.3131 |
| 1020040 | 18,357 | 3 | 4 | 0.3261 | 0.3277 | 0.3534 | 0.3555 |
| 1130007 | 26,018 | 3 | 5 | 0.3434 | 0.3453 | 0.3858 | 0.3887 |

The largest one-step distance between adjacent meters is
0.1630022 by chord and 0.1631832 by arc, rounding up. Every
bound in the round columns exceeds it. An interval of the
[fixed-current update](../beacon/Support.lean) controls how
a field change travels with other transfers held fixed. Within
one live write, a change to an early transfer can change later
transfers. Those two descriptions have different domains.

### Check the minima

Around any directed cycle the clock offsets cancel, so the mean
length of a step is a lower bound. For integer lengths $w$, the
[solver](cycle.py) finds a cycle of length $K$ and total $C$ and
supplies potentials satisfying $K w_{ij}\le C+p_j-p_i$ on
**every** link. The offsets $p_i/C$ attain the speed $C/K$.
For round distances take $w=\lfloor 10^6 D\rfloor$. Offsets
$p_i/(C+K)$ work at speed $(C+K)/(10^6 K)$, at most one
millionth above the lower bound, subject to chart arithmetic.

[Clock.lean](Clock.lean) proves both inequalities.
[The certificates](clocks.json) give each cycle, its labels,
all offsets through the potentials, and both limits.
[Independent checks](test_clocks.py) rebuild step distances by
graph search and round distances from the twelve original
corners. Both distance rules survive at larger speeds. We have
neither a joint embedding of the entire causal order nor a
measurement distinguishing a surface from an interior.
