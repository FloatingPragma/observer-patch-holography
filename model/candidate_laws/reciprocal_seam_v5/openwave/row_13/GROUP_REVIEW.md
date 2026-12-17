# Independent check of the ten-holder grouping bound

**2a · The certificate holds.** I checked the [integer weights](three_groups.json)
without solving the optimization. On the [registered occupied ten](OUTWARD.md)
I grouped layouts by their positive counts on disjoint active pairs and
by the positive bits of every untouched seat. These give 433 conservation
equalities and 1,272 orientation inequalities. Other active gates preserve
the chosen orientation and commute with its turn. In each mixed two-order
block the sum of the two chosen orientation projectors, one pulled back
from the output, has smaller eigenvalue at least $2/7$. Indeed the squared
cut change is at most 36. Both hop and stay probabilities lie between
$24/49$ and $25/49$ by the [turn bound](RANK_MEETING.md#why-a-meeting-cannot-stay-dark).
This allows coherence and arbitrary correlations with the other orders.

I multiplied the inequalities in the stated direction. Adding the
nonpositive rows with nonnegative weights can only lower the objective.
I then unfolded all 193 sweeps. For sweep $i=-96,\ldots,96$ take
integer weight $w_i=4^{|i|}5^{96-|i|}$. With residual rows $r_0,\ldots,r_4$
from [the calculation](three_groups.py), take the entrywise minimum
over layouts of $w_i r_0+w_{i-1}r_4$ at each interior boundary,
$w_{-96}\min r_0$ at the start and $w_{96}\min r_4$ at the end.
Add the weighted minima at the three interior cuts of each sweep.
Dividing by $4\cdot10^{12}\sum_i w_i$ gives, rounded down,

| Question | Qualifying layouts out of 210 | Direct lower bound |
|---|---:|---:|
| Three groups | 81 | .0000001748148 |
| Three pairs | 125 | .00592118016 |
| Apart | 81 | .00167303725 |
| Three touch | 165 | .03580433068 |

These numbers check the slightly weaker bounds with the two endpoint
allowances. The 193 sweeps run forward from the chosen boundary, with
the peak 96 sweeps later. One terminal stop is drawn independently per
copy. No claim applies to each individual stop.

**Control.** Start with positive seats 0,1,2,7,8,9. If link 2 waits
at every appointment, the first three remain positive, already
excluding all four three-group placements. Parking link 6 as well
keeps the middle pair of positive ranks five seats apart. Three pairs
then also has probability zero. These arguments permit all other
turns and the electric waits. Conversely, the three gaps can all be
two, as on 0,2,3,5,6,8. That report counts for neither three pairs
nor apart.

**2b · Limit.** The ranks use [guide seat order](../baryons/GUIDE.md).
The probabilities concern simultaneous positive-charge reports.
Identity of groups across appointments, equal colours, binding and
the cost of independent separation do not follow.
