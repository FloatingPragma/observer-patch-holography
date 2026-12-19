# Does the whole life of a disappearing pair have a fixed price?

**The recorded work per pair depends on whether the charges
moved before disappearing.** The difference has the same sign
at both prices on all 36 settled L2 spheres. Five histories
clear five detector errors on both comparisons individually.
A common initial energy per pair can explain the two groups
only with additional exchange or energy left over.

[Plan](PLAN.md) · [Delivery reader](read.py) · [Groups and measurements](result.json)
· [Independent graph check](test_cost.py) · [Finite accounting](Book.lean)
· [Matched neutral experiment](../twins/README.md)

## 1 · Follow every meeting

Homes 0 and 319 recover the same [quiet](../quiet/README.md)
and [repeat](../repeat/README.md) histories at their seals.
Count a write on each origin's own clock, reference modular
interval $\pi/(6\log 3)$. Follow vacancies and doubles through
all slots of the measured appointments. Each move through
a single carries one signed discrepancy. Join the two tracks
whenever two discrepancies meet, even if the loads stay fixed.
This allows energy and identity to be exchanged at a like
meeting. The independent check builds a graph whose edges
are occupied legs between successive encounters.

Use an entire connected group only if it has no surviving
discrepancy. It has $k$ initial discrepancies of each sign,
$k$ opposite meetings and at least $k$ transfers. Each opposite
meeting counts as one transfer. Pool groups with additional
moves separately from those with just the $k$ transfers.
Waiting is allowed in either class. Both occur on every
history. The names `slow` and `fast` in the report distinguish
the number of moves. They say nothing about measured speeds.

## 2a · Compare work per opening pair

Let $k_s,k_f$ count pairs in the groups with and without extra
moves on one start. Weight each signed gain by $1/k_s$ or
$-1/k_f$ respectively, assigning zero to omitted groups.
The [work reader](../cycles/METHOD.md) uses these weighted
gains $F$ in the numerator and all gains $f$ in the field
balance. The transfer-first constant becomes
$\langle F,f\rangle/12$. Form the contrast **before** the
covariance calculation. Give each start equal weight.

| L2 series | Pairs with / without extra moves | Instrument | Transfer first | Midpoint |
|---|---:|---|---:|---:|
| 12 quiet | 178 / 47 | Opening | 0.159 ± 0.042 | 0.089 ± 0.041 |
| | | Loop | 0.195 ± 0.032 | 0.165 ± 0.035 |
| | | Joint | 0.171 ± 0.014 | 0.137 ± 0.015 |
| 24 repeat | 387 / 122 | Opening | 0.221 ± 0.033 | 0.189 ± 0.028 |
| | | Loop | 0.231 ± 0.026 | 0.214 ± 0.028 |
| | | Joint | 0.222 ± 0.012 | 0.204 ± 0.012 |

Errors are conditional detector standard errors in action units.
These are two comparisons on previously examined histories.
The opening minus loop controls lie within 1.43 errors of
zero. Gauss balance fixes 0.0450 and 0.0365 respectively
of these mean differences. A [further check](ROBUST.md)
allows a different price mixture on each start. It retains
a positive gap even after subtracting this fixed contribution.

## 2b · What an energy account must supply

Assume stationary energy units. In a group write $W$ for
the total work paid to the electric field, $I$ for other net
input less residual energy. Include arbitrary kinetic and
stored energies and exchanges between events. If each opening
sign has its own common energy on this start, summing balances
over the group cancels every internal payment. [The finite
proof](Book.lean) gives

$$
W=k(m_++m_-)+I,\qquad
\frac{W_s}{k_s}-\frac{W_f}{k_f}
=\frac{I_s}{k_s}-\frac{I_f}{k_f}.
$$

For any fixed common convex mixture of the two prices, the
smaller of the two joint five-error lower limits on the mean
difference is above **0.0601** on Quiet and **0.1468** on Repeat.
Both endpoint limits must hold. If the extra-move groups
receive no net additional supply on average, the direct groups
must lose or retain at least that much beyond the measured work
per pair on average. The limits are external averages across
starts. They do not assign that difference to every group.

An empty final **charge** record does not imply an empty
energy account. Exchange with singles or other groups, an
unequal initial energy, neutral products, or a different
physical reading of work all remain possible. The
[neutral test](../twins/README.md) removes the assumption of
equal energies of different initial pairs.
