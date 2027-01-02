# Can any clock read from the complete signed histories work?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
Keep the total grant fixed. In each pair the signed books of **10,
23, 38 and 40** agree through clearance. Even together, they cannot
date three replies at 23 consistently with either proposed price at
40. This excludes every deterministic clock restricted to those
books, including clocks with arbitrary memory, subject to the
conversion assumptions below. The final law remains open.

[Forecast and grants](TWINS_PLAN.md) · [Native books](twins.json.gz) ·
[Exact checks](twins.py) · [A finite alternative](MEMORY.md)

## 2a · What changes with the grant?

Use command one after first clearance, zero shift and route, thresholds
113 and 118. At $(21,38,10,3,8,19)$ give $(8,8,8,8,0,1)m$ in A
and $(7,8,8,7,3,0)m$ in B. In particular neither 23 nor 40 receives
a grant. The register at 40 records the latest receipt count of 19
carried by each payment. Subtract the opening count 121, clipping at
zero. Call the result $f_j$ at receipt $j$. This reference is supplied.
At the selected indices all marks exceed 121. Using the first delivered
120 instead leaves each of the interval ratios unchanged.

The table reports each priority separately with the same results.
The last two columns give the three selected marks in each purchase.
The indices are $1+2m,1+33m/10,1+46m/10$.

| $m$ | Receipts at 40 | Selected indices | A | B |
|---:|---:|---|---|---|
| 30, exploratory control | 145 | 61, 100, 139 | 62, 101, 140 | 77, 131, 170 |
| 150 | 723 | 301, 496, 691 | 317, 512, 707 | 398, 659, 857 |
| 210 | 1013 | 421, 694, 967 | 443, 716, 989 | 557, 923, 1199 |
| 330 | 1592 | 661, 1090, 1519 | 698, 1127, 1556 | 878, 1451, 1886 |

The separate payment recurrence agrees on all eight native books and
both endpoint histories. At each payout from 23 to 40 the clipped
count retained at 23 in that replay equals the one reaching 40.
The four other signed books do differ. The comparison withholds them,
the marks, and the choice of grants from the proposed clock at 23.
Giving it the total budget cannot help. A marked clock can distinguish
these preparations.

## 2b · Three replies

Each receipt at 40 comes from 23. For $j=1,4,7,\ldots$ the next
issue at 40 goes back to 23. Call its receipt at 23 $W_j$. At that
point exactly $j$ issues to 40 have occurred. Let $R_j$ date receipt
$j$ at 40. Thus $R_j<W_j<R_{j+1}$ whenever the upper receipt exists.
There is no bound on one-way transit and no requirement to finish
a payout before a part can arrive.

Use $R_j=p(j-1)+qf_j$ at 40 for $(p,q)$ equal to $(20,19)$ or
$(79,77)$. A stationary comparison allows a separate positive scale
and origin in each purchase. For the selected $i,j,k$, monotonicity
at each endpoint gives

```math
\frac{R_j-R_{i+1}}{R_{k+1}-R_{i+1}}
<\frac{W_j-W_i}{W_k-W_i}<
\frac{R_{j+1}-R_i}{R_k-R_i}.
```

Every forecast held. A requires a fraction between 0.49 and 0.51.
B requires more than 0.52. At $m=330$ the bounds tighten to
$(0.497,0.503)$ and $(0.534,0.538)$ respectively, rounding outward
to contain both price choices. Identical inputs to a clock at 23 give
one ratio, unchanged by affine conversion. They cannot give both.
Changing the time law within a purchase, receiving additional
information or changing the price rule at 40 can evade this result.

## How little weight could 40 give the mark?

The following stronger test came after the forecasts. Use $m=330$.
Give A complete freedom to refit both prices. Normalize B's price per
receipt to one and call its price per advance $t\ge0$. In the time
units of the common clock at 23, rescaled so B has these dates, write

```math
R^A_j=a(j-1)+b f^A_j+c,\quad R^B_j=j-1+t f^B_j,\quad a>0,\ b\ge0 .
```

Each shared $W_j$ needs the two open intervals to overlap. Four
comparisons suffice. Each line uses one endpoint from each purchase.

| $j$ | Required comparison | Weight |
|---:|---|---:|
| 76 | $75a+98b+c-98t<76$ | 12 |
| 121 | $120a+158b+c-158t<121$ | 2353 |
| 1108 | $-1108a-1148b-c+1475t<-1107$ | 7275 |
| 1585 | $1584a+1625b+c-1955t<1585$ | 4910 |

The weighted sum gives $758625t<14550$, or **$t<194/10115$**.
Neither proposed price comes close. This exclusion tolerates errors.
In B receipt units, let each 40 date differ from its formula by at
most $e$, and the aligned $W_j$ dates at 23 differ across purchases
by at most $e$. Each right side can increase by $3e$. Since the
weights sum to 14550, the exclusion still holds at $e=16$ for both
tested prices. This error budget concerns absolute date residuals
after one stationary conversion per purchase.

**Sharpness for these two observers.** At the limiting price use
$(a,b,c)=(10291,62,9851)/10115$. [The reader](twins.py) checks weak
overlap at all 531 replies. At $t=0$, $(a,b,c)=(1,0,0)$ gives strict
overlap. Interpolate to get strict overlap everywhere below the limit.
Choose a common date for each reply in its overlap. Both receipt lists
increase, so these dates increase. Insert the intervening issues from
23 just after the preceding reply and before their earliest possible
receipts in the two lists. The first issue can be placed before both
first receipts. Place remaining local entries in order in the free
intervals. Each return issue at 40 fits between the prompting receipt
and its reply. All other doors at 40 go to collectors. The construction
imposes no dates at other stations. It proves sharpness for a common
dating of the two identical 23 books under these comparisons, without
claiming a physical duration.

The same ceiling holds using the first delivered mark, 120. All eight
marks in the four comparisons exceed 121. The shift cancels in the
weighted sum. Change 9851 to 9983 in the limiting origin numerator.
The check repeats all 531 overlaps, including the initial receipts.

## Replay

Run `python -IBS twins.py` here. With the full simulator installation
`python -IB acquire.py --twins` repeats both native traversals at both
receipt priorities. The SHA-256 of the decompressed archive is
`46b001749635c86ea0673f4efa8b92e3a17c618cb779a47bcf3e6e73e547fbfc`.
Both traversal orders are deterministic controls. The held cases were
chosen after exploratory recurrences at other sizes. No independent
measurement of elapsed time was used.
