# How much time can one reply take?

**2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
Use the [nine purchases](README.md) at the two receipt priorities.
For these bounds keep grants 5150 and 5153 through launch $6r$, with
$r=257$. The final law remains open. The [calculation](conversion.py)
uses signed order and the marks at 40. It assumes the following clocks.

* At 40 date receipt $j$ by
  $R_j=p(j-1)+q\max(0,3\lfloor(j-1)/3\rfloor-1)$. The first increase
  in the mark above 121 is two. Later increases are three.
* At 23 date **each posting** by adding a positive duration for its
  peer and sign. Use one six-price table for O, X and, when included, Y.
  Call the receipt prices from 38, 10 and 40 respectively $x,y,z$.
  Write $s$ for the sum of the three issue prices and $u$ for the issue
  price to 10. Let $n=1$ for ordinary priority and $n=2$ for reversed.
* Use stationary conversion into comparison units. Allow a fresh origin
  at 23 for each purchase. Every receipt follows the corresponding
  issue. Transit times can vary freely. A payout can finish after an
  earlier part has arrived. No dates are imposed at other stations.

In these books 40 receives only from 23. Its only issues to a worker go
back to 23. The two other doors end at collectors. Thus any path to or
from 40 in the order of local postings and matched payments passes
through the corresponding direct contacts with 23. Other paths between
postings at 23 respect its local order. Strict comparisons on these two
chains suffice to place the undated events of this finite order. Extra
observations or simultaneous events could restrict the construction.

## How long is a repeat?

Put $H=3(p+q)$, $L=p-q$, $N=2r-1=513$. Starting at launch two, the
two successive three-launch intervals at 23 in O have durations

```math
a=3s+7x+y+z,\qquad b=3s+6x+2y+z.
```

Count the signed entries through the next completion in the
[books](records.py). X exchanges $a$ and $b$. Both repeat with
$T=a+b=2H+\tau$. Write $\alpha=a-H$ and $\beta=b-H$.

For $m=0,\ldots,N$, the reply to receipt $1+3m$ reaches 23 by the
next launch. That launch ends with the payment to 40. Therefore

```math
R_{1+3m}<V_{2+3m}<R_{2+3m}.
```

Average O and X after aligning their first receipts at 40. With $h$
the average of their $V_2$ dates, the alternating differences cancel.
We get $0<h<p$ and $0<h+q+m\tau/2<p$ for $1\le m\le N$. Intersect
the open intervals for $h$ at $0,1,N$. This gives exactly

```math
-\min\left(\frac{p}{r-1},\frac{2(p+q)}N\right)
<\tau<\frac{2L}N .
```

At 20 and 19 this is $-20/256< T-234 < 2/513$. If the first jump
instead counts all three raw advances, remove the $q$ offset in the
inequalities for $h$. Then $|\tau|<2p/N$.

At each boundary set all prices except $z=T/2$ to zero and choose
$V_2=\max(0,-q-N\tau/2)$, replacing $q$ by zero here for raw advances.
The launch dates jump once per reply. [The check](conversion.py)
verifies weak order even on Y. A strict interior realization follows
by starting with $T=2H$, $V_2=L/2$ and perturbing the zero costs
slightly upward. Equivalently use the positive integer
[construction](spectrum.py) for the clipped case. For raw prices
$V_2=p/2$ leaves slack. Strict feasible points approaching either
boundary and their convex combinations attain the open interval.

## Three stops with no supplied mark reference

At the cut 19 has reached 121. Observer 40 holds 119 for 19, then
receives 120 three times followed by 123. Charging the advance above
121 uses a supplied reference. Instead take the first received mark
as the local zero. Each jump now counts three, including the first.
Observer 23 also reads 120 at the first launch. [The replay](relay.py)
compares both **raw** lists before any subtraction.

With this local rule, consider $D=2(V_5-V_4)/(V_{10}-V_4)$ on O.
The following bounds are sharp even with O alone. Each remains sharp
when the same table must also work in X and Y.

| Priority | $(20,19)$ | $(79,77)$ |
|---|---:|---:|
| Ordinary | $D>23/39$ | $D>116/195$ |
| Reversed | $D>77/117$ | $D>155/234$ |

**Proof.** Put $W=T/2$ and $C=V_5-V_4=s+2x+z$. Thus $D=C/W$.
The replies to receipts one and four each leave cost $s+nx$
through the next completion. In O this gives
$V_2>s+nx-\min(0,\alpha)$. For $i=0,1$ the issue to 40 in launch
$3+6i$ occurs at $V_2+iT+s+3x+y$. It is followed by one issue to 10.
The matched receipt at 40 occurs at $2p+2iH$. Combining gives

```math
2s+(n+4)x-(x-y)<2p-i\tau+\min(0,\alpha).
```

Write $k=6/(n+4)$. Then

```math
\begin{aligned}
W-C &= 2s+6x-\tfrac32(x-y)\\
&< 2kp+(\tfrac32-k-ki)\tau
 +(2-2k)s+k\min(0,\alpha)+(2k-3)\alpha .
\end{aligned}
```

Here $x-y=2\alpha-\tau$. Since $1\le k\le6/5$, the terms involving
$s$ and $\alpha$ together are nonpositive. Choose $i=0$ for
$\tau\le0$ and $i=1$ otherwise. After division by $W=H+\tau/2$
the upper bound is largest at zero since $(3/2-k)H>kp$.
Hence $D>1-2kp/H$.

For the limit take $x=y=2p/(n+4)$, $z=H-8x$, $s=0$ and set $V_2$
to $nx,2x,(n+1)x$ in O, X, Y respectively. [The integer test](conversion.py)
checks all payments and returns weakly. Mix with a strict interior
point as above. The marked alternative still predicts $D=p/H$
since both intervals start after the first jump.

## A sharp lower bound for the reply

The table gives the **infimum of $z/(T/2)$**. These fractions apply
to the clipped marks. The first column requires O and X. The last
adds the control with two units at 10.

| Priority | $(p,q)$ | O and X | O, X and Y |
|---|---|---:|---:|
| Ordinary | 20, 19 | 1467/1579 | 76212/80003 |
| Ordinary | 79, 77 | 231183/240007 | 52002/53335 |
| Reversed | 20, 19 | 1523/1579 | 1536/1579 |
| Reversed | 79, 77 | 235595/240007 | 236544/240007 |

Write $d=s+nx$. In O and X, entries after the first reply up to
completion two cost $d$. Thus $V_2>d$. Taking $m=1$ above gives
$d+\alpha<L$ in O and $d+\beta<L$ in X. At $m=N$ the O reply
again leaves cost $d$. Compare this last lower bound with the upper
bound at $m=1$ to get $d<p+(r-1)\tau$. Consequently

```math
nx<\min(L-\tau/2,\ p+(r-1)\tau),\qquad
z=H+2\tau-3s-8x-3\beta>H+2\tau-3L-(8-3n)x.
```

Substitute the upper bound for $x$ and divide by $H+\tau/2$.
The resulting two linear fractions decrease then increase. For a
numerator $c+e\tau$ check the sign of $2He-c$. They meet at
$\tau=-2q/N$. Set $x=y=(L+q/N)/n$, $s=0$, $V_2=nx$ in both trials
and $z=H+\tau/2-8x$. This gives the first column in the limit.

## Why the control tightens the bound

Y has the same repeat $T$. Its first half is $a-x-u$. At launch two
the tail after the reply costs $d+y+u$. Launch eight ends with payment
to 40 followed by an issue costing $u$. Only the payment itself must
precede receipt eight. Hence
$d+y+u<V_2^{Y}<L-\tau+u$.
The last Y reply leaves cost $d$. Substituting the same upper bound
for $V_2^{Y}$ in the last lower bound yields

```math
d+y<L-\tau,\qquad
d+(x+y)/2<p+(r-3/2)\tau .
```

**Ordinary priority.** Combine $d+\alpha<L$ with each inequality in
turn. Then

```math
x<\min\left(\frac{3L-2\tau-3s}{4},
             \frac{L+p+(r-2)\tau-2s}{3}\right),\qquad
z>H+2\tau-3L/2-5x-3s/2 .
```

After substitution a positive $s$ only raises the bound. Divide by
$H+\tau/2$. Again the slopes have opposite signs and the minimum
is at the intersection. Set
$\tau=(9L-4(L+p))/(6+4(r-2))$,
$x=(3L-2\tau)/4$, $y=L-\tau-x$, $s=0$.

**Reversed priority.** Let $A=L-d-\alpha$ and $B=L-\tau-d-y$.
Both are positive. The final replies in O and Y give respectively
$A>-q-(r-1)\tau-\alpha$ and $B>-q-(r-1)\tau-\beta$.
Thus

```math
z=H-3L+3\tau+A+2B>
H-3L+3\tau+\max(0,-2q-N\tau).
```

After division the minimum occurs at $\tau=-2q/N$. Set
$x=y=q/N$, $s=L-q/N$ and put all of $s$ on the issue to 38.

For both controls use $z=H+\tau/2-3s-(13x+3y)/2$ and take $V_2$
to be $d,d,d+y$ in O, X, Y. For every boundary in the table
[the integer check](conversion.py) tests each payment and reply,
including the first and last. Weak order holds even when delivery
must wait for completion. Mix each limiting assignment with a strictly
feasible one with positive prices. The ratios approach the listed
values. Strict order excludes equality. These are bounds under the
specified clocks. They do not establish which clock observers carry.
