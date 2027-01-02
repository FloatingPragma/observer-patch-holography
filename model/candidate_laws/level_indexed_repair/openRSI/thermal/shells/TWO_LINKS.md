# One of two delivery times must vary

**2b · OW-26/27 · bounded Level 202 opening 1486.** Can observer 19 use a fixed time for delivery from 8, and 40 a fixed time from 23? On [the seven purchases](SEVEN_PLAN.md) the [local price of 20 and 19](MARK_PRICES.md) permits either choice separately, even with the reverse journey taking the same time. The two choices together fail. Two paths through the other stations determine the least possible sum of the two delay spreads. The bound holds with arbitrary clock origins and arbitrary nonnegative handling times between postings.

[Signed records](seven.json.gz) · [Exact replay](two_links.py) · [A direct reply under other rate assumptions](ONE_BOUNDARY.md)

## What 19 and 40 compare

Use command, route and shift zero, thresholds 113 and 118. Clear after each purchase without resets. Number receipts from the first clearance. In both priorities separately 19 records 198 receipts per purchase and 40 records R, equal to 150, 147 or 144. Let $f_i$ be the mark at 19 from 40 less 122, and $g_j$ the mark at 40 from 19 less 121.

Price each receipt at 20 and each unit of mark advance at $20c$. Set $A=20(198+cR)$ and $B=20(R+198c)$. Assume stationary conversion by matching the two periods and apply it over both purchases, including the cut. In 19's units the receipt dates, up to independent additive origins, are

```math
a_i=20(i+c f_i),\qquad b_j=(A/B)\,20(j+c g_j).
```

Identify each transfer by the two postings with the same occurrence number on its directed link. Keep their direction and the signed order at each station. Write $U_i$ for the issue at 8 paying 19 its receipt i and $V_j$ for the issue at 23 paying 40 its receipt j. Require strictly positive elapsed time across the witnessed paths. The first two purchases suffice.

| Path between issues | Intervening stations | Marks at the two eventual receipts |
|---|---|---|
| $U_{59}$ before $V_{R-110}$ | 8 to 21 to 38 to 23 | $f_{59}=R-113$, $g_{R-110}=56$ |
| $V_{R+1}$ before $U_{200}$ | 23 to 10 to 3 to 8 | $g_{R+1}=197$, $f_{200}=R-2$ |

Thus 8's interval of issues strictly contains 23's. At receipt the order of **lengths** reverses for $0\le c\lt 1$. On 19's clock the two receipts span 141 gaps and 111 units of mark advance. At 40 they span 111 gaps and 141 units of advance. The excess at 40 in 19's units is

```math
D=20\left[\frac{A}{B}(111+141c)-(141+111c)\right] =20\frac{(111\cdot198-141R)(1-c^2)}{R+198c}.
```

Let $\lambda_i$ and $\mu_j$ be the elapsed delivery times from these issues to their respective receipts. Subtract the issue intervals from the receipt intervals. The origins disappear, giving

```math
(\lambda_{59}-\lambda_{200})+(\mu_{R+1}-\mu_{R-110})>D.
```

The two delay spreads, each defined as maximum minus minimum on its own link, must therefore sum to more than D. Even at $c=1$ the necessary inequality excludes two constant delays. This latter observation needs no claim that the endpoint clock fits at equality.

| R | D at $c=19/20$ in 19's units |
|---:|---:|
| 150 | $234/49$ |
| 147 | $16263/2234$ |
| 144 | $403/41$ |

This prediction concerns issue to receipt. It allows fixed reciprocal physical flight with extra variable reporting delays. A test of flight requires independent bounds on those delays. The clock conversion is also a hypothesis.

## Why the bound is sharp

For every $19/20\le c\lt 1$ the infimum of the sum of the two spreads over all 104 purchases is D. The data allow all variation on either link. Here is a constructive test preserving the same endpoint dates throughout, even with ordered cuts. Use $a_i$ and $b_j+1$ for the two clocks. Place successive cuts at $hA-31$ for h from 0 to 104. The offset is a choice of alignment.

**Strict controls.** Choose one endpoint only, either 19 or 40. Set both directions on its link to duration $99/10$. Have this endpoint post every outgoing payment to its neighbour $1/10$ after the receipt immediately preceding it. All other dates except endpoint receipts and cuts are free subject to the signed orders. Both choices pass separately.

**Limiting schedules.** Define $q=a_{59}-b_{R-110}$ and $p=a_{200}-b_{R+1}$ without the added one. Then $q-p=D$. First allow ties in the orders. Require every delivery to 19 and 40 to take times in these intervals.

| Schedule | To 19 | To 40 |
|---|---:|---:|
| Vary 19 | $[2+p,2+q]$ | $3$ |
| Vary 40 | $2+q$ | $[3,3+D]$ |

The replay verifies both. For either schedule, mix all dates with an arbitrarily small positive fraction of the strict control that keeps the **other** incoming link constant. All orders become strict. The other link stays constant, and the sum of the spreads tends to D. Mixing the two limiting schedules in any proportions before making the order strict also allows any split of D in the limit.

## How the replay verifies a continuum

For each priority and grant row the signed books repeat exactly. From purchase two onward the carried marks repeat after subtracting the corresponding whole-purchase increments. Thus the first purchase and one repeated purchase suffice to construct dates using the cuts above. Each fixed date or delay interval for an issue with known receipt gives an interval of allowed dates for that posting.

Multiply the dates by $10B$ and put $u=20(1-c)$. Every endpoint of an allowed interval is quadratic or lower in u. Write the polynomials in the basis $(1-u)^2,2u(1-u),u^2$. For a product of two linear functions with endpoint pairs $(a,b)$ and $(d,e)$ the doubled coefficients are $(2ad,ae+bd,2be)$. The replay works with these integers. For each coefficient separately traverse the directed posting graph in order. Carry forward the greatest preceding lower bound, including the opening cut. At an assigned interval raise the bound to its lower endpoint if needed and check against its upper endpoint. Check the closing cut as well. These tests construct weak schedules coefficient by coefficient. Their weighted sum is feasible for every u in the range.

For a strict control require strict separation of all comparable assigned postings and cuts in the last coefficient. The weight $u^2$ is positive. Between assigned postings the remaining finite graph admits strict dates by adding a sufficiently small positive increment on each step in the traversal. This preserves all fixed times. No shared time of an unobserved service step is used.

Run **python3 -IBS two_links.py** for both priorities, the two paths, the four controls and the three bounds.
