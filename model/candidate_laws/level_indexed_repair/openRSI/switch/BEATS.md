# Which of P's receipts will carry T's next answer?

**2b · Level-indexed repair v0.1, bounded Level 202.** At width five, P and T cannot both assign a constant duration to each of their own receipts and preserve the order in their two books. The same one-way reports and reply rhythm at width seven allow both clocks to be uniform. **The position of a reply within P's intake changes which clock calibrations survive.**

## The reports

Use the [two branches](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/coprime/README.md) with P and T registered to each other. P and its partner start with 321 units each. Each branch station starts with one. Compare T starting at door zero and at door one on separate releases. P's full turns separate intakes. Each contains one payment from its partner, plus possible replies from the eight-input branch and from T. T receives one payment from P per intake and returns one every three. Keep T's credits 25 through 96.

| Width | P | T | T's first reply in the window, door zero / one | Position in P's intake |
|---|---:|---:|---:|---|
| 5 | 7317592 | 7317571 | 25 / 27 | first |
| 7 | 167772 | 167775 | 26 / 25 | second or third |

At T's credit $j$, write $C_j$ for the P credit reported there. If T replies from this credit, write $R_j$ for the P credit receiving that reply. The [books](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/coprime/books.json.gz) establish

$$P_{C_j}\prec T_j,\qquad T_j\prec P_{R_j}\ \text{on replies}.$$

Test increasing translations of both local books to one additive scale on just these arrows and the local orders. The translated dates must obey the strict inequalities. The test has no common start or scheduler duration.

## What order alone excludes

Let $F_P,F_T$ each be the ratio of longest to shortest translated receipt interval in the window, including intervening credits at P. At width five the two books require

$$F_P F_T > 4/3.$$

For door zero the entries give

$$T_{40}\prec P_{67}\prec P_{69}\prec T_{41}\prec T_{43}\prec P_{72}.$$

For door one use $T_{27},P_{44},P_{46},T_{28},T_{30},P_{49}$. A single T tick covers more than two minimum P ticks. The next two T ticks fit inside three maximum P ticks, proving the claim.

The bound is sharp on this interface. Give P one unit per credit. Set

$$y_j=\max_i \{C_i + a(j-i)\},\qquad
a(d)=\begin{cases}3d/2 & d\ge0,\\2d & d<0.\end{cases}$$

This gives T gaps in $[3/2,2]$ and $y_j\ge C_j$. The [replay](beats.py) checks $y_j\le R_j$ on every reply. Mix these dates with any small positive fraction of the strict construction below. The product approaches $4/3$.

## A clock that repeats every three credits

Keep P uniform. Suppose T's gap after a reply is $A$, followed by $B,C$ in order, repeated. Write $D=B+C$ and $G=A+D$. Require separation at least $f>0$ on each reported arrow, including any waiting, in units of one P tick. Every strict dating admits some such bound on this finite domain.

For door zero use $k=46$, for door one use $k=30$. On both, $R_k-C_{k-5}=8$ and $C_{k+19}-R_k=33$. Counting T intervals gives

$$G+D\le8-2f,\qquad 7G-D\ge33+2f.$$

Hence $D/G$ is bounded by the smaller of $(8-2f)/G-1$ and $7-(33+2f)/G$. Their intersection at $G=41/8$ maximizes that bound. Since the shorter of $B,C$ costs at most $D/2$,

$$F_T\ge\frac{2(G-D)}{D}\ge\frac{36+32f}{23-16f}>\frac{36}{23}.$$

Also $C_{k+3}-R_k=5$ and $R_{i+21}-C_i=36$ for $i=25,33$ respectively. Thus $5+2f\le G\le(36-2f)/7$, so **$f\le1/16$**. Both bounds are sharp. Take

$$A=9/4+2f,\qquad B=C=23/16-f.$$

Starting T's clock at zero on 25 for the calculation, call the resulting dates $y_j$. Add an offset in $[\max_j(C_j-y_j)+f,\min_{j\text{ replying}}(R_j-y_j)-f]$. The replay verifies feasibility at $f=0$ and $1/16$. Interpolating the dates and offset works throughout because all constraints are linear.

**Control.** At width seven a constant $41/24$ per T credit permits $f=5/12$ on each release by the same offset check. Width five door zero and width seven door one agree on every $C_j$ and every replying $j$. At width five $R_j=C_j+1$. At width seven $R_j-C_j$ is two or three. The opposite order test on the same incoming reports guards against inferring the timing obstruction from the periods alone.

## Predicting the other book from twelve replies

Run a separate retrospective test at width five. Supply only the first twelve P reply dates on each release to the calculation. Keep P uniform, T replying every three credits and each reply first in the intake. Assume a common translated interval $G$ between replies across the hand change. Allow two different starting offsets. Drop every nonreply arrow and all information about the other branch. No price measurements enter the prediction.

Number replies from $n=0$. If P dates them at integer credits $r_n$, T's corresponding dates must satisfy

$$r_n-1+f\le x+nG\le r_n-f.$$

Within each release eliminate its own $x$ by comparing each pair $i<j$. The necessary and sufficient conditions are

$$\frac{r_j-r_i-1+2f}{j-i}\le G\le\frac{r_j-r_i+1-2f}{j-i}.$$

For some $f>0$ the intersection exists exactly when the largest lower bound at zero is strictly below the smallest upper bound at zero. This comparison includes both releases. To extend a prefix, take these two endpoints $L,U$. Every next integer $r_n$ lies strictly between $\max_{i<n}(r_i-1+(n-i)L)$ and $\min_{i<n}(r_i+1+(n-i)U)$. Try every such integer and intersect again. At full length compare every lower with every upper bound to find the largest allowed $f$.

Exactly ten paired continuations survive to 24 replies per release. They agree on **18 of the 24 withheld P dates**. The only ambiguous dates correspond to T credits 70, 73, 91, 94 on door zero and 78, 81 on door one. The largest margin of any runner-up is $1/30$. Requiring $1/30<f\le1/16$ leaves one continuation, and all 24 of its dates match the archive. The alternatives refer to possible dates under this restricted clock test. No alternate execution of the specified repair has been inferred.

Run `python3 -IBS beats.py` here. The comparisons reuse the [recorded releases](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/coprime/check.py). A separate measurement of elapsed intervals would be needed to justify a particular margin or the three repeating gaps. Other clocks and other reports remain possible. These records belong to a different preparation from the [turns at 170](WAIT.md).
