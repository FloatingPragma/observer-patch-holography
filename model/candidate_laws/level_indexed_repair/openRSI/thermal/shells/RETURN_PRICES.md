# Three clocks tested by the return to 23

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Suppose 23 gives each receipt the same duration when dating completed payouts. Can 40 also price its receipts and the advances of 19's mark at 20 to 19, or at 79 to 77, with a stationary conversion? **No. Receipts 1, 6 and 7 suffice to exclude both.** A part of a payout may arrive early. There is no upper bound on transmission time in the argument.

We give the whole range of prices that still fit, with an explicit extension to 19. [Pricing information at 23 as well](RELAY_MARK.md) changes the answer for both excluded prices.

[Native books](extra_ten.json.gz) · [Replay](return_prices.py) · [The earlier three singles](SINGLE_LAGS.md) · [A different test on command zero](RELAY_DATES.md)

## The three dates to compare

Use command **one**, zero shift and route, 113/118, after first clearance. O gives $N=20r$ each to 21 and 38, $r=2,3,4,5,6$. X gives one extra unit to 10 in the same purchase. Use both priorities separately. Observer 23 gets no grant. Its [completed intakes and payouts](LAUNCH_CLOCK.md) have matching counts. Each payout spends the preceding intake.

Start local counts at the purchase. Use $R_j$ for receipt $j$ at 40 and $C_s$ for the payout completion at 23 with cumulative receipt count $s$. Use $I_s$ instead for the separate test at intake completion. Write inequalities for causal precedence. The first reply from 40 reaches 23 by count 3. The sixth payment to 40 is the last issue in its payout. The reply to receipt 7 reaches 23 by count $b=22$ on O and $b=21$ on X. Thus on both priorities

```math
 R_1<C_3<C_{16}<R_6<R_7<C_b .
```

These comparisons use the [ordinals on directed contacts](trit.py). They remain true for intake dates. In particular the sixth receipt, absent from the earlier every-third test, supplies a lower bound without a delivery convention for doubles.

Let a receipt cost one and an advance of the other observer's mark cost $t\ge0$. At 40 use clipped advance $f_j=\max(0,m_j-121)$ for the arriving mark $m_j$ of 19. Up to an arbitrary origin $R_j=j+t f_j$. The first three marks are 120, the next three 123, then 126. Write $C_s=h+xs$ with unknown origin $h$ and positive unit $x$ in the comparison. A stationary conversion requires

```math
 13x<5+2t,\qquad (b-16)x>1+3t .
```

Even with $b=22$ this gives $t<17/27$. Both $19/20$ and $77/79$ fail. With the clipped prices the first six receipts can still fit when dating payouts. With intakes on O the three readings $R_1<I_3$, $I_8<R_3$, $R_4<I_{12}$ already give $5x<2$ and $4x>1+2t$. The replay checks each of these first failing prefixes with the complete order, dating only 23's chosen stops and 40's prefix.

**An independent measurement at 23.** Keep the price at 40 but drop the count rule at 23. Time the three payout completions on a separate line at 23. With a stationary conversion, their intervals must obey

```math
 \frac{C_b-C_{16}}{C_{16}-C_3}>\frac{1+3t}{5+2t}.
```

For $19/20$ this is above $77/138$. On O the count ratio is only $6/13$. Neither a synchronized origin nor subtraction of an assumed propagation time is required. The price and stationarity are joint hypotheses. The books give no independent line duration.

## Sharp prices with the count rule

For raw prices replace $f_j$ by $m_j-120$, which advances by three on the first jump. At 19 use 122 for the clipping reference and 121 for the first raw mark of 40. The sharp range is **$0\le t<t_{\ast}$**. Choose one type of stop at 23 in each test. Put $J=6r-2$ on O and $J=6r-5$ on X.

| Preparation and stop at 23 | Clipped $t_{\ast}$ | Raw $t_{\ast}$ |
|---|---:|---:|
| O intake | $(J-1)/(8J-31)$ | $1/5$ |
| O payout | $2(J-1)/(7J-20)$ | $1/2$ |
| X intake or payout | $2(J-1)/(7J-20)$ | $1/2$ |

The same O intake upper limits are necessary for payout dates if every payout containing a payment to 40 must finish before that receipt. Each such payout completes at the same count as its intake. The ordinary payout test allows receipt while the payout is unfinished.

**Necessity.** Use $T$ for the selected stop. Each row below gives three strict comparisons $R_i<T_a$, $T_c<R_m$, $R_l<T_d$. Thus $(c-a)x<R_m-R_i$ and $(d-c)x>R_l-R_m$. Eliminating $x$ gives exactly the table. On these books $m_j=120+3\lfloor(j-1)/3\rfloor$.

| Test | $(i,a)$ | $(c,m)$ | $(l,d)$ |
|---|---|---|---|
| O intake, clipped | $(1,3)$ | $(26,9)$ | $(J,3J)$ |
| O payout or either X, clipped | $(1,3)$ | $(16,6)$ | $(J,3J)$ |
| O intake, raw | $(1,3)$ | $(8,3)$ | $(4,12)$ |
| O payout, raw | $(4,12)$ | $(16,6)$ | $(10,30)$ |
| X, raw | $(1,3)$ | $(7,3)$ | $(7,21)$ |

**Sufficiency on all twenty records.** Price 19 and 40 with the same rule and set both first dates to 1 in the comparison. This is an available choice of origins. Simultaneity has not been measured. At $t=0$ use $x=1/3,h=1/6$. At the excluded endpoint take

```math
 x_{\ast}=(1+t_{\ast}-e)/3,\qquad h_{\ast}=1-3x_{\ast},
 \qquad e=\begin{cases}t_{\ast} /(J-1)&\text{clipped},\\0&\text{raw}.\end{cases}
```

The replay propagates the latest dated predecessor through all eight signed books. Every comparison is strict at zero and weak at the endpoint. Linear interpolation in $(t,x,h)$ makes every comparison strict before the endpoint. Undated events of a finite order can be inserted between their dated predecessors and successors, breaking ties in local order where needed. No shared date for the purchase was imposed. This proves feasibility for the tested causal order. It does not calibrate proper time.

**A fixed test across purchases.** Using the $r=6$ O endpoint in every book also passes weakly. The common sharp clipped ceilings are $33/241$ for intakes and $33/109$ for payouts. For a different comparison set $t=1/3$ and use $N=60$ with clipped payouts. O fails at $15/46$ while X passes up to $24/71$. The signed records and raw marks at 19 and 40 agree across these two purchases. The turns at 23 distinguish them.

## How far must a varying conversion move?

Keep the interval prices at 40 and set one receipt at 23 to one unit. Allow a different positive conversion on each consecutive interval of 40. Leave 19's dates free here. If $H$ and $h$ are the largest and smallest conversions, these are the **sharp infima** of $H/h$ for either of the two proposed prices, raw or clipped.

| Stops at 23 | Infimum | At $t=19/20$ |
|---|---:|---:|
| O intake | $5(1+3t)/8$ | $77/32$ |
| O payout | $(4+6t)/7$ | $97/70$ |
| X either | $2(1+3t)/5$ | $77/50$ |

For each receipt $i$ at 40 let $L_i,U_i$ be the last preceding and first succeeding chosen count at 23, using the entire causal order. Every receipt here has a lower bound. Use infinity for a missing upper bound. Let $a_i=i+t f_i$. The necessary inequalities are

```math
 H>A=\max_{i>j}\frac{L_i-U_j}{a_i-a_j},
 \qquad
 h<B=\min_{i>j}\frac{U_i-L_j}{a_i-a_j}.
```

Each follows by bounding a difference of two dates. The replay obtains $(A,B)$ equal to $(5/2,4/(1+3t))$, $(2,14/(4+6t))$ and $(2,5/(1+3t))$ in table order. In each case $A>B>0$.

Conversely choose $H>A$ and $0<h<B$. For each $j$ draw a continuous function through $(a_j,L_j)$ with slope $H$ on the left and $h$ on the right. Their pointwise maximum has all secant slopes between $h$ and $H$. At every $a_i$ its value is at least $L_i$ and strictly below $U_i$ by the two bounds. Shift it up by the same sufficiently small amount at every point to give a strictly feasible conversion. Hence $A/B$ is sharp. A conversion allowed to vary this much still needs a physical explanation.

**What if 19 must share the conversion?** Give 19 and 40 the same prices, first date and conversion function into 23's units. This adds an assumption to the last test. Merge the two receipt lists by price date. For a tie intersect the two allowed intervals. The replay verifies the price order on every comparable pair and applies the same envelope to the merged list. For both prices, raw and clipped, the O intake bounds stay unchanged. For O payouts and either X stop, $A=2$ but now $B=1/(2t-1)$. On O payout 16 by count precedes receipt 6 at 40 and receipt 5 at 19 precedes payout 17. The order between those two receipts comes from the shared price dates. On X use counts 25 and 26 with receipts 9 at 40 and 8 at 19. Each spans one count around an interval priced at $2t-1$. At $19/20$ the conversion ratio must exceed $9/5$ in these cases.

Run `python3 -IBS return_prices.py` here. The test uses strict order between comparable records and exact proposed dates. Allow timing and detector errors when checking the interval inequality in an experiment.
