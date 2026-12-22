# Can the same location follow the released vacancy?

**Three closes on one settled sphere rule out a particular position
assignment.** Give a vacancy one location inside its reported patch
at each write. Let it move causally in the optical ball that describes
the signal times. The two intervening trips together need more than
**2.3494** wall periods with immediate visibility, or more than
**2.0137** with a common unknown latency. Assigning exactly two wall
periods fails in either case. Changing the interior lapse cannot fix
that assignment.

[Reader](release.py) · [Record and bounds](release.json) ·
[Controls](test_release.py) · [Angular calibration](PATCH.md)

## 1 · One released history

This is a retrospective search for a counterexample to extending the
[controlled construction](CAP.md). The input is case 108 in the
[earlier two-way experiment](../belt/mail_receipts.json). The
preparation holds the two transmitters through write 164. The law
chooses subsequent movements. Settlement comes on 177. All 20
receivers agree on the active record. From the last local contact
word per write read the closing loads directly.

| Active write | Only vacancy | Only double |
|---:|---:|---:|
| 171 | 15 | 19 |
| 172 | 3 | 5 |
| 173 | 12 | 15 |

An independent [hand trace](second.json) starting at 1 visits
15 → 6 → 0 → 4 → 3 on write 172 and 3 → 8 → 17 → 12 on 173.
It first reaches a detector at 8 on 177. Only the three closing
loads enter the timing obstruction. No intermediate contact needs
a physical position or duration. The laboratory reference remains
$\pi/(6\ln 3)$ per active origin write. The three closes do not
by themselves measure two elapsed wall periods between these homes.

## 2a · A shared middle event constrains both angles

Use the closed home patches in the [measured chart](../exchange/chart.json)
and the regular round calibration. Let $a,b,d$ be convex combinations
of unit corner directions at 15, 3 and 12. Their normalized rays are
the proposed locations. With $c=1/\sqrt5$ their squared norms lie
between $h=(1+2c)/3$ and one. The rows of both cross blocks are the
corners $(0,7,10)$ of 3. The column orders are $(4,9,5)$ of 15 and
$(3,2,6)$ of 12.

$$
 \begin{pmatrix}-c&-c&c\\-1&-c&-c\\-c&-1&-c\end{pmatrix},
 \qquad
 \begin{pmatrix}-1&-c&-c\\-c&-c&c\\-c&c&c\end{pmatrix}.
$$

The two row maxima sum to zero on every row. Hence $b\cdot(a+d)\le0$.
**At least one turn spans 90° or more.** One can also bound the total
angle without specifying how the two periods split.

Let $X,Y$ be the cosines of the two angles. Both are at most $m=c/h$.
If both are nonpositive the sum is at least 180°. Otherwise call the
positive one $X$. The dot product inequality gives $Y\le-\sqrt h X$.
The function $\arccos X+\arccos(-\sqrt h X)$ decreases on $[0,m]$
by differentiation. Thus the sum is at least 169.1591°. This still
holds if each angle is capped at 144°, since each is at least
$\arccos m>44°$. For entry errors $e=10^{-12}$ use $h-e$ in place
of $h$, $c+e$ in the numerator of $m$ and add $2e/(h-e)$ to the
upper bound on $Y$. The same monotonicity holds, as follows by
squaring the derivative comparison. The [intervals](release.json)
allow this rounding margin. Physical calibration errors require
separate bounds.

## 2b · Convert the sum to a deadline

The [paired readings](PATCH.md) give reciprocal response bins 3
at $\beta=144°$ and 1 at $\gamma=60°$ using edge midpoints. Assume
the same optical distances across preparations, reciprocal fastest
propagation, a common wall scale and no exterior shortcut. Use any
increasing concave time $D(\theta)$ with $D(0)=0$, including the
whole spherical cap family. Immediate first visibility implies
$D(\beta)>2$. A common unknown detection delay or launch advance
still gives $D(\beta)-D(\gamma)>1$ by subtracting the bins.
Concavity gives $D(\beta)/\beta\ge
[D(\beta)-D(\gamma)]/(\beta-\gamma)$ and
$D(\theta)\ge\min(\theta,\beta)D(\beta)/\beta$.
Sum the two legs. The lower bounds in wall periods are
$2(169.1591)/144$ and $169.1591/84$, rounded down in the headline.
The reader also encloses the angular calibration at the two radar
pairs. An arbitrary positive conformal factor leaves null cones
unchanged.

**Control.** Assign corner 0 of 3 on arrival from corner 5 and
corner 7 of 3 on departure to corner 6. Both legs would be 63.435°
in a hemisphere allowing 71° per period. That hemisphere fits every
visible angular bin. This apparent fit silently moves the middle
point. One continuous worldline cannot use it.

**Scope.** There is no assumption of shared cosmic time. To apply
the contradiction one must identify the elapsed wall budget from
171 to 173. For example, equal periods with aligned phases at 15 and
12 would give two. An offset at 3 cancels. A later phase at 12,
different launch delays, a different relation of load to location
or another optical geometry could evade the bound. No terminal sign,
postulated particle, gravitational equation or fine clock calibration
is needed for this conditional test. The next physical comparison is
to time both endpoints independently with the same receiver. The
vacancy could carry an internal distinction while a broader response
supplies the position an observer can actually track.
