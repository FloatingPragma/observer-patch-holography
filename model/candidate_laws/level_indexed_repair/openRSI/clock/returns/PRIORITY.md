# How priority changes the largest range the clocks allow

**2a and 2b · OW-26 and OW-27 calibration · Bounded Level 202, opening 1486.** Compare receipts at supported observers 19 and 21. Suppose each has a constant proper period between receipts, P and Q respectively. Count every receipt locally, including those from other payers. Leave 8's clock and the launch dates free. For a flat comparison with signal speed one, the [signed records](PACKETS.md) give these sharp upper limits.

| Settings | Largest possible separation of 19 and 21, in units of P | Q/P at the limit |
|---|---:|---:|
| Ordinary priority, 496 | 1/6 | 2/3 |
| Reversed priority, 496 | 1/3 | 2/3 |
| One stationary placement and one pair of clock assignments for both priorities | 1/6 | 2/3 |

If 8 also stays at rest, the same bounds hold for the **sum of the distances** from 19 to 8 and 8 to 21. A moving relay still gives the straight separation bound. With strictly increasing local dates these limits are suprema. The records supply neither a positive lower bound on the straight separation nor a measurement of the periods. Reversing priority changes the test. It need not move any laboratory.

## Short comparisons for both priorities

Write $t_i=iP$ at 19 and $s_j=\theta+jQ$ at 21 in a flat rest chart. Only the date differences after matching matter. A forward pair $(i,j)$ means there is a path from receipt i at 19 through 8 to receipt j at 21. A backward pair means the opposite order. Use the preceding receipt at an issuer and the actual receipt at the destination. At 8 require receipt before issue in its signed book. This does not say that the issue was immediate.

For each issue at 8 to 21 take the latest available input from 19. For each receipt at 8 from 21 take the next available output to 19. Keep paths with positive endpoint counts. Select the first forward pair $(k,m)$ with these two backward pairs.

| Priority | Earlier backward pair | Later backward pair |
|---|---|---|
| Ordinary | $(k-1,m-2)$ | $(k+1,m+1)$ |
| Reversed | $(k,m-1)$ | $(k+2,m+2)$ |

On the ordinary settings the [original selection](CORRIDOR.md) gives $k=22,36$ on three probes, $26,40$ on three clocks, $28,44$ on uneven and $22,30,42,56$ on two readings, with $m=(3k+2)/2$. For reversed priority increase k by one and m by two. The [twelve changed-grant controls](../../../experiments/tidal_shape/registration/sky/RECEIPTS.md#changing-one-grant) separately give the same pairs as three probes.

Let D be the straight separation, or the route sum if 8 stays fixed. Every forward path requires $s_m\ge t_k+D$. Combining with the two backward paths gives

| Priority | Necessary interval for Q |
|---|---|
| Ordinary | $(P+2D)/2\le Q\le P-2D$ |
| Reversed | $2D\le Q\le P-D$ |

Both endpoint inequalities become equalities at the stated limits. Thus a positive local delay on any of the three paths keeps the length strictly below its limit. A calibrated minimum delay common to each path adds to D in this table. With unequal delays keep them in each inequality separately.

**A measured offset would matter.** At $Q/P=2/3$ every panel gives $\max_{\rm forward}(3i-2j)=-2$ ordinary and $-3$ reversed, and $\min_{\rm backward}(3i-2j)=-1$ for both. Thus in units $P=60$, $Q=40$, a comparison fixing $\theta=-36$ gives ceilings of 4 and 16. At the respective optima the required offsets are $-30$ and $-40$. The origin at each station here is extrapolated from its own first receipt. A shared origin is an extra calibration.

## All eight signed histories fit up to the limit

The [integer replay](priority.py) uses every issue and receipt, matching by directed link and occurrence. The outgoing entries to 42 have no return in this comparison. Keep grants at their recorded local positions. Fit the observed order with unrestricted local handling, direct light on isolated channels and **zero** wait from light arrival to registration. This checks the comparisons in the books. It imposes no additional duration on a grant, no proposed scheduler timing, and no obligation to predict the calendars from local data before the trial.

Use P = 12 and Q = 8. Give the links 19–8, 8–21 and 21–38 length a and the remaining links length e. Use these three assignments.

| Assignment | a | e | Offset at 21 | Minimum gap between consecutive signed entries |
|---|---:|---:|---:|---:|
| Separate limits | 1 ordinary, 2 reversed | 0 | −6 ordinary, −8 reversed | 0 |
| Shared limit | 1 | 0 | −6 | 0 |
| Strict control | 1/5000 | 1/5000 | −6 | 1/5000 |

Make a vertex for each transfer. Its variable is the issue date. The receiver's date adds the link length. Each adjacent pair of entries in a local book therefore gives a lower bound on one issue date from another. Fix the issue dates for receipts at 19 and 21 by subtraction. In topological order propagate the largest incoming bound and check it against each prescribed date. For the strict control require two small units between adjacent issue variables, leaving at least one unit between the entries. All three checks cover 3,859,716 entries and 1,425,668 internal transfers including controls.

Mix the strict assignment with either limiting one by any strictly positive weight on the control. Every inequality is linear in dates and lengths, hence local order is strict and the two periods stay fixed. The lengths can be realized together. Place 8 and 38 a distance e apart. Place 21 at distance a from each. Complete the other side from 38 through 23, 10 and 3 to 8 along four sides of a regular pentagon of side e, away from 21. Put 40 at distance e from 23 and 19 on the extension from 21 through 8 at distance a from 8. Thus the straight separation reaches $2a$ and approaches the tabulated limit. A common choice of lengths and receipt calendars works across both priorities using the shared limit.

**An ambiguity survives perfect timing.** The only observed internal neighbour of 19 is 8. Rotate 19 around 8. Every link length and every issue, first arrival and registration date stays the same. If the bearing angle at 8 between 19 and 21 is $\alpha$, their separation in this construction is $2a\sin(\alpha/2)$. It can be arbitrarily small with the same positive link lengths. A bearing at 8 together with the two spoke ranges, or an independent direct radar comparison between 19 and 21, tests this freedom.

## A source prediction on reversed priority

Use the [supported plane](CORRIDOR.md#eliminate-the-other-clock) with initial straight separation L, longitudinal component z, and $U'=F(U)$ on 19. The tests below allow 8 to move. Let A be the forward phase cost starting at $t_k$ for a change $L-z$ in u and $B_i$ the backward cost ending at $t_i$ for a change $L+z$. The reversed paths require
$$
 A+B_k\le Q,\qquad 2Q\le2P-A-B_{k+2}.
$$
Thus $3A+2B_k+B_{k+2}\le2P$. Even without regular 21, if $\rho=(s_m-s_{m-1})/(s_{m+2}-s_m)$ is measured, require $A+B_k\le\rho(t_{k+2}-t_k-A-B_{k+2})$. This last version also allows irregular 19.

Return to regular receipts. For nondecreasing F all costs end by $t_{k+2}$, so $q(t_{k+2})=\log F(U(t_{k+2}))\ge\log(3L/P)$. Starting flat through $t_k$, this constrains the measured source via
$$
 \frac12\int_{t_k}^{t_{k+2}}(t_{k+2}-t)G_{19}(t)\,dt
 \ge\log(3L/P).
$$
The [same balance and error requirements](CORRIDOR.md#a-lower-bound-from-the-early-receipts) apply before substituting stress. A later exposure cannot supply this integral.

**Can a freely moving 8 still reply in time?** Suppose $L/P\ge335/1000$ and $G_{19}\ge0$ through the last receipt N. Then $3L/P>(501/500)^2$. Convexity from the flat start makes F at least $r^{2+s}$ at $t_{k+2}+sP$ for $s\ge0$ within the watch, with $r=501/500$. Use the [velocity elimination](CORRIDOR.md) on returns from 19 through 8 to 19 in consecutive receipt gaps starting at $1,k-1,k+2,N-1$. Put $H=N-k-2$. The first pair bounds the same positive constant of free motion from above as before. On the last pair even the weaker bound $F\ge r^{1+s}$ gives
$$
 r^2\frac{r^{H-1}-r}{1-r^{-H}}\le\lambda\le\frac{k-1}{k-3}.
$$
The lower endpoint exceeds the upper by more than $1/500$ on every reversed setting. The proposed ratio excludes this combination of source, clocks, geometry and free motion for **any** launch velocity. For ordinary priority the [corresponding test](CORRIDOR.md) already excludes $167/1000$. Neither ratio is measured by the books.

Run **python3 -IBS priority.py**. These are conditional tests of physical calibration. No row grade changes.
