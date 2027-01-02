# Can three trains of receipts all serve as clocks?

**2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** On each of [nine purchases](ORDER.md), every pair can run regularly in the recorded order. All three together cannot. The following limits apply to these trains and this order. The physical clock and the final law remain open.

## What counts as a pulse?

Number the receipts from one after the purchase boundary. Include every receipt from the stated payer, even inside a group. As in the [radar comparison](../../../../../openRSI/switch/transit/intake/dial/radar/README.md), use the order of the actual entries. Follow each receipt back through the matching issue and the local histories.

| Pulse | Receiver | Payer | Count |
|---|---:|---:|---:|
| $U_i$ | 75 | 54 | 17 |
| $V_i$ | 81 | 112 | 9 |
| $X_i$ | 54 | 75 | 19 |

Fit a separate origin and positive period to each train in comparable units. A date represents a possible assignment respecting the order. The assignments need not be unique. For any two trains the following dates extend strictly to **every signed entry** in each purchase. Write the first train as $i$ and give the first date and step of the other.

| Pair | First date | Step |
|---|---:|---:|
| $U,V$ | $19/6$ | $5/3$ |
| $U,X$ | $5/34$ | $15/17$ |
| $V,X$ | $-29/26$ | $7/13$ |

## A sharp inconsistency

Write nominal $U_i=i$ and let each pulse differ from its own nominal date by at most $\epsilon$ in that unit. The order gives five comparisons on each purchase.

$$
V_2\prec U_5,\quad V_8\prec U_{15},\quad
U_1\prec X_2,\quad U_{16}\prec X_{19},\quad X_{16}\prec V_7.
$$

Each comparison allows less than $2\epsilon$ of reversal in nominal dates. By linear interpolation of those dates,

$$
\bar V_7=(\bar V_2+5\bar V_8)/6 < 40/3+2\epsilon,\qquad
\bar X_{16}=(3\bar X_2+14\bar X_{19})/17 > 227/17-2\epsilon.
$$

The last comparison requires $\bar X_{16}<\bar V_7+2\epsilon$. The gap is $1/51$, hence **$\epsilon>1/306$**. With weak order at equality take the first date and step of $V$ to be $(511/153,5/3)$ and of $X$ to be $(1/9,15/17)$. The replay extends the resulting windows to all entries. Mix that assignment with any strictly ordered dating, keeping the nominal trains. An arbitrarily small positive fraction gives a strict assignment for any larger tolerance.

## What two regular clocks permit

Hold $U,V$ regular and let $X$ vary. Set $x=X_8$, $y=X_{11}$, $z=X_{17}$ at lifetime receipts 55, 63 and 79. Their ratio is $r=(z-x)/(y-x)$. Equal spacing of $X$ alone gives three. Against $U$ the order places $x,y,z$ strictly in $(6,7),(8,9),(14,15)$. Also $x<V_3$ and $z<V_8$. With $s$ the period of $V$,

$$
V_3<\min(5+s,15-5s),\qquad
\frac83< r < \frac{5s}{8-V_3}\leq\frac{25}4.
$$

For the lower limit move $x$ and $z$ down and $y$ up. For the upper limit first increase $z$ to $V_8$, decrease $y$ to 8 and increase $x$ to $V_3$. The bound increases up to $s=5/3$ and then decreases.

Both limits are sharp even with $V_3-x=V_8-z$. On the eight matched meetings this requires equal delays between the two launches and their respective closes. On B with 12 and 50 the second match fails, so this extra equality there is only an algebraic check.

| Limit | $(x,y,z)$ | First $V$ and step |
|---|---|---|
| $8/3$ | $(6,9,14)$ | $(17/5,8/5)$ |
| $25/4$ | $(20/3,8,15)$ | $(10/3,5/3)$ |

Both rows extend in weak order. With the strict $U,V$ pair above set $x=31/5$, $z=x+25/3$ and $y=x+(z-x)/r$. This works for $3,35/8,9/2$, with both differences $3/10$. Interpolation between a strict witness and either limit realizes every intermediate ratio.

## How much variation does a specified ratio cost?

Now allow all three trains the same error bound again. Add just the specified $r>3$ at 54. Denote the nominal $X$ period by $h$. The comparisons $X_3\prec U_2$ and $U_{16}\prec X_{19}$ give $16h>14-4\epsilon$. The equation $z-ry+(r-1)x=0$ gives $(3r-9)h\le 2r\epsilon$. Together these require

$$
\epsilon > \frac{21(r-3)}{22r-18}
=\begin{cases}231/626 & r=35/8,\\7/18 & r=9/2.\end{cases}
$$

For each of these two limits put $h=(14-4\epsilon)/16$ and $\bar X_3=2+2\epsilon$. Raise $x,z$ by $\epsilon$ above their nominal dates and lower $y$ by $\epsilon$. Choose a regular $V$ through $V_3=x,V_8=z$. The weak assignment extends. Mix with the strict witness at the same ratio. The equality of the two differences survives and both become positive. This establishes sharpness for the stated constraints. Imposing all repeatable delivery equations would be a further restriction.

[Exact replay](periods.py) uses rational endpoints. It propagates the earliest allowed dates in causal order. For strict witnesses it rescales all endpoints to integers and multiplies by one more than the number of entries, leaving room for every intervening path. The bounds concern possible dates of these readings. The records supply no conversion of a period to seconds.
