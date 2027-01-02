# How long could the other seven runs last?

**2b · Opening 1486.** Suppose the burst starts at 19 have equal proper
period P and 19 is supported in the [plane used for the energy test](ENERGY.md).
For each other observer, separately assume free motion through its bracketed
starts. No clock rate is assumed at that observer. In units of P the
[96 comparisons](README.md) then give these bounds on the elapsed proper time S
from its first to its last fully bracketed burst start.

| Site | Lower bound | Strict upper bound | Largest outer span T | Largest width W |
|---|---:|---:|---:|---:|
| 8 | 195 | 200.5 | 199 | 1 |
| 21 | 192 | 201.5 | 199 | 2 |
| 3 | 190 | 200.5 | 198 | 2 |
| 38 | 190 | 203.5 | 199 | 4 |
| 10 | 186 | 203.5 | 199 | 4 |
| 23 | 190 | 203.5 | 199 | 4 |
| 40 | 182 | 205.5 | 199 | 6 |

The [integer check](duration.py) takes the most conservative endpoints over
the finite menu. These are necessary bounds. A joint realization of seven
free paths is a separate question.

## Two coordinates an observer can bracket

Set $P=1$. Write $[l,e]$ for the first bracket and $[g,h]$ for the last,
with $T=h-l$. A bracket $[a,b]$ means that the remote event lies in the
causal future of start a at 19 and in the causal past of start b there.
Assume the plane covers all those paths without shortcuts.

Between timelike endpoints the maximum proper time in the unrestricted
plane chart is
$$
 \sqrt{\Delta J\left(\Delta v-|\Delta X|^2/\Delta u\right)}.
$$
Indeed, use u as parameter, apply Cauchy to the integral of
$\sqrt{v'-|X'|^2}/F$ and use $\int|X'|^2du\ge|\Delta X|^2/\Delta u$.
Null pieces at constant u add no proper time. A timelike geodesic attains the
bound since $p=dX/du$ and $q=ds/dJ$ are constant by transverse and null
translation symmetry. Joining the causal paths to and from 19 with its segment
between e and g proves $S\ge g-e$.

Put $M=\sqrt{1+|p|^2}$ and $r=q/M$. The null coordinate
$$
 N=(v-2p\cdot X+|p|^2u)/M^2
$$
is nondecreasing along causal paths by completing the square.
On the free path $dv=|p|^2du+q^2dJ$.
Thus $Y=s/M$ equals $N/r$ and $rJ$ up to two constant offsets.
On 19 these coordinates are $A=U/r$ and $C=rJ(U)$.
Write $f=F(U)/r$ so $A'=f$ and $C'=1/f$.
In particular f is nondecreasing. Differences of Y between any two visits
are bounded above by each of the two outer coordinate differences and
below by each inner difference. The offsets cancel.

## Covering an unknown crossing

Take H where f crosses one in $[l,h]$, using l when f stays above one
and h when it stays below. For **any** intervening bracket $[a,b]$,
splitting the free path there gives
$$
 S/M\le A(b)-A(l)+C(h)-C(a).
$$
Suppose $b\le H$. If a previous bracket begins at x and ends by a,
with $x>e$, compare it to the first visit. Then
$$
 (a-l)f(a)\ge A(a)-A(l)\ge C(x)-C(e)\ge(x-e)/f(a).
$$
If $H\le a+\sqrt{(a-l)(x-e)}$ then $(a-l)f(a)\ge H-a$.
The saving of at least $(a-l)(1-f(a))$ before a pays for the excess
of at most $(H-a)(1/f(a)-1)$ from a to H. On $[a,b]$ the first
integrand is at most one, and on $[H,h]$ the second is at most one.
Hence $S/M\le T+b-a$.

Reverse the intervals and exchange A and C for the other case.
A following bracket starting at or after b and ending at $y<g$
gives $f(b)^2\le(h-b)/(g-y)$.
The same bound on $S/M$ follows when
$b-\sqrt{(h-b)(g-y)}\le H\le a$.
For each width limit W the reader covers the possible real crossings
by these closed intervals. It rounds each square root down and requires
coverage of every whole unit segment, including both endpoints.
Taking the smallest successful width yields $S/M\le T+W$.

## Removing the unknown transverse speed

A visit bracketed by $[a,b]$ satisfies $2|X|\le U(b)-U(a)$ by the
outward and inward light cones. Compare the first visit with one at
$[a,b]$ where $a>e$. Since X is affine in u,
$$
 2|p|\le\frac{A(e)-A(l)+A(b)-A(a)}{A(a)-A(e)}.
$$
The first ratio is at most $(e-l)/(a-e)$ by monotonicity of f.
For the second use the preceding bound on $f(b)$.
Choose two brackets contained in $[e,a]$, the first ending at z and
the second starting at $x>z$. Their Y difference implies
$A(a)-A(e)\ge C(x)-C(z)$. Multiplying by $A(a)-A(e)$ and applying
Cauchy on $[z,x]$ gives $A(a)-A(e)\ge x-z$. Consequently
$$
 2|p|\le\frac{e-l}{a-e}+
 \frac{b-a}{x-z}\sqrt{\frac{h-b}{g-y}}.
$$
The reader finds a witness at or below $2/15$ for each site in each
trial. It checks positivity before squaring. Thus $M-1\le 1/450$.
As $T+W<225$, the extra duration is less than half a period.
This proves the upper column. With uncertainty only in a common period,
multiply the lower bounds by its lower endpoint and upper bounds by its
upper endpoint. Unequal periods require new brackets in proper units.
