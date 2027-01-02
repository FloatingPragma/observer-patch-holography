# How much can the time of one direct payment vary?

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** In a scan of nine purchases, one of the two directions between 21 and 38 in one purchase must have a longest issue-to-receipt time more than **162.071101 times** its shortest, on the clock assumptions below. A schedule fits the selected exchanges at **162.071102**. Comparing 312 with 728 alone forces a factor greater than **63.36**.

These are individual payments. Each delay runs from the signed issue to its matching signed receipt. There is no intermediate station. If the physical travel part is a common positive duration in a given direction and trial, **more than 99.38%** of at least one measured delay must be something else, such as waiting for delivery to be recorded.

[Signed records](fronts.json.gz) · [Complete-duration comparison](SCAN.md) · [Exact replay](exchanges.py) · [Inequality weights and dates](exchange_bounds.json) · [A separate pulse test](BEARINGS.md#the-direct-link-from-21-to-38)

## Which payments?

Use command, route and shift zero at thresholds 113 and 118. At the first clearance admit $X=104j$ at 3 and the remaining $1040-X$ at 10 together. Read the first lap, separately for each intake priority. Match issues and receipts by directed ordinal. Number the signed entries in each local book from one after the cut.

On 21's book take the first issue to 38, then the first receipt from 38, and so on. At 38 take the matching receipts and issues. In each retained round the four events are strictly ordered

```math
21\text{ sends}\ \to\ 38\text{ receives}\ \to\ 38\text{ sends}\ \to\ 21\text{ receives}\ \to\ 21\text{ sends next}.
```

This uses local order and actual payments. It makes no assumption about which unit is returned. At 21 the first two pairs are entries (4,5) and (10,11). At 38 they are (3,6) and (9,12) for ordinary priority, or (4,6) and (10,12) reversed.

| j | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Rounds retained | 15 | 30 | 46 | 62 | 62 | 62 | 46 | 30 | 15 |

For every two columns the shorter retained list has the same **signed payment past** in both. The replay checks all 36 pairs at both priorities using the [predecessor test](../PAST_93.md#when-can-a-third-observer-tell-the-histories-apart). It starts with identical signed prefixes of all eight books and trims them until each incoming payment has its matching issue. On 312 and 728 this includes entries through 275 at 21 and 276 at 38. At 0 versus 1040 no common first exchange survives. The counts here specify the tested lists, with no claim that they are all maximal.

## Two clock premises

1. Equal signed payment pasts after the same local start give equal **elapsed** readings at that station. Apply this to the selected events at 21 and at 38 including issues. Neither station receives the external grants. A clock with a separate phase record or information from a donor about its initial purchase could break this premise.
2. Conversion is stationary during each comparison. The [whole-duration hypothesis](SCAN.md#one-power-of-the-count-for-eight-observers) assigns duration $c_i\sqrt{N_i}$ to station i with the same gain at every purchase. The recorded totals at 21 and 38 are $9(21+j)$ and $9(31-j)$ respectively. Divide local readings by the corresponding gain. The rate converting 38 to 21 is therefore

```math
g_j=\sqrt{(21+j)/(31-j)} .
```

Only the relative conversions matter. A measured set of conversions gives the same test if proportional to these. Neither premise identifies signed posting number with proper time. Origins are arbitrary, independently at each purchase.

Write $a_i,b_i$ for the issue and return receipt dates at 21 and $s_i,t_i$ for the receipt and next issue at 38 in round i. Each of these local dates relative to the first selected event on its book is shared across the columns containing that round. In units of 21, with an independent offset $\phi_j$, the two measured delays are

```math
U_{ji}=g_js_i+\phi_j-a_i,\qquad V_{ji}=b_i-g_jt_i-\phi_j.
```

Both must be positive. Also $t_i\gt s_i$ and $a_{i+1}\gt b_i$. Subtracting two U values or two V values removes the unknown offset. **Even two payments in the same direction cannot have equal delays in both purchases** if the rates differ. The following bounds quantify the obstruction with unrestricted dates. In each direction and each purchase divide its largest delay by its smallest. Let C be the largest of those separate ratios.

## Sharp bound for two purchases

For n common rounds let q be the ratio of the higher conversion to the lower. Absorb the lower into the units of 38. For $q\gt1$ the infimum of C for these four event lists is

```math
C_{2m+1}=2q^m-1,\qquad C_{2m}=(1+q)q^{m-1}-1 .
```

For at least two rounds actual C is strictly larger. The two-rate cases from the archive give the following values.

| Purchases | n | q | Infimum rounded |
|---|---:|---:|---:|
| 104, 936 | 15 | 15/11 | 16.535575 |
| 208, 832 | 30 | 29/23 | 57.030695 |
| 312, 728 | 46 | 7/6 | 63.360806 |
| 416, 624 | 62 | 27/25 | 19.930326 |

**Necessity.** Translate the two local clocks so both offsets vanish. This solves two affine equations because the slopes differ. Reverse the order of rounds, negate all dates and interchange receipt and issue at each station. This preserves the comparisons with the forward and reverse delays exchanged. Average the original and reflected schedules. Every directional constraint $U_i\le C U_k$ or $V_i\le C V_k$ is linear for fixed C. Hence all constraints still hold, including the strict orders. In the averaged schedule the two directional minima agree within each trial. Call them l in the lower trial and h in the higher.

The two outgoing delays differ by $(q-1)s_i$ and the two returning delays, in reverse order, by $(q-1)t_i$. Put $x_i=(q-1)s_i$. The last pair therefore obeys

```math
x_n\le Ch-l,\qquad x_n<(q-1)t_n\le Cl-h.
```

The earlier return at the high conversion and the next issue at the low conversion give $s_{i+1}\ge a_{i+1}+l\gt b_i+l\ge qt_i+h+l$. In particular

```math
x_{i+1}>q x_i+(q-1)(h+l).
```

For $2m+1$ rounds the centre has $t_{m+1}=-s_{m+1}\gt0$. Using this positive t in the first step and iterating gives $x_n\gt(q^m-1)(h+l)$ for $m\ge1$. For $2m$ rounds use both central legs in the lower trial. Since $s_{m+1}=-t_m$, the central separation exceeds $2l$, so

```math
x_n>(q^{m-1}-1)(h+l)+(q-1)q^{m-1}l.
```

In both cases $x_n\le C\min(l,h)-\max(l,h)$. Dividing by the smaller minimum proves the bounds.

**Sharpness.** First allow touching dates. Set $s_i=t_i=z_i$. Use a central 0 for odd lengths or the central pair $-1,1$ for even lengths. Extend to the right by $z_{i+1}=qz_i+2$ and reflect to the left by sign reversal. Set $a_i=\min(z_i,qz_i)-1$ and $b_i=\max(z_i,qz_i)+1$. Direct substitution gives both minima one and each maximum the claimed infimum. To make every order strict take $s_i=z_i-\epsilon$, $t_i=z_i+\epsilon$, move $a_i$ later by $\epsilon$ and $b_i$ earlier by $\epsilon$. All four delays remain positive for small enough $\epsilon$ and the ratios approach the stated value.

## All nine purchases together

The two-purchase constructions use different intermediate dates. The selected events at nine purchases have to share one list per station. The resulting bounds are

```math
162.071101\ \le\ \inf C\ \le\ 162.071102 .
```

Every feasible C exceeds the lower endpoint. Here is how to check both claims from the [integer certificate](exchange_bounds.json). The search used linear programming. The [proof check](exchanges.py) uses only integer arithmetic for the certificate.

* Start each date list at zero, ordered $a_1,b_1,a_2,b_2,\ldots$ and $s_1,t_1,s_2,t_2,\ldots$. Use the **123 consecutive gaps** at 21 followed by the 123 at 38. For each j in increasing order append the triple $\phi_j,l_j,h_j$, where l and h now bound the outgoing and returning delays from below. All 273 variables are positive. In particular $\phi_j=U_{j1}$.
* At candidate bound c take four row forms per round in this order, numbered 0 through 3. Each must be nonnegative.

```math
U_{ji}-l_j,\qquad c l_j-U_{ji},\qquad V_{ji}-h_j,\qquad c h_j-V_{ji}.
```

* For $c=162.071101$ each entry of **weights** gives j, zero-based round, row number and a positive multiplier. Add those rows with these multipliers. Every coefficient of the sum is strictly negative. No positive variables can satisfy the inequalities.
* For $c=162.071102$ the 273 entries of **schedule** give positive variables making all 1472 row forms strictly positive.
* Bound each square root by adjacent multiples of $10^{-24}$ by squaring integers. Use upper bounds on every coefficient in the weighted sum, lower bounds in the schedule test. The signs already hold with this rounding.

**Control and scope.** With equal conversions use dates $4i,4i+1,4i+2,4i+3$ in causal order, with zero relative offset. Both delay ratios are one. The upper examples specify only the selected exchanges and their order. Extending those dates to the other six books, the remainder of each exposure or a particular geometry could impose stronger restrictions. The lower bounds continue to apply under additional requirements. They use neither synchronous starts nor a particular mass or radius.

In the stream attaining C, any common travel part is at most the shortest delay. At least $1-1/C$ of the longest delay must then be left over. This comparison cannot distinguish a changing path from variable handling at a fixed path length. An independent [pulse spacing and bearing measurement](BEARINGS.md) could check the clock conversion without treating the payments as immediate signals.

Run **python3 -IBS exchanges.py** for both priorities, the two-rate controls and the nine-purchase certificate.
