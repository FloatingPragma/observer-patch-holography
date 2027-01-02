# Can the same delay follow a payout of one or two units?

**2a and 2b · OW-26/27 · bounded Level 202 opening 1486.** Yes. On the [two purchases O and X](EXTRA_TEN.md), observer 23 can complete its payouts to 40 at a fixed time before the corresponding receipts, even when 23 changes the size of its payout. With a suitable alignment the same fixed delay works in both directions on that link and both directions between 19 and 8. Aligning the first receipts instead can rule out reciprocity on the link at 19. Only completed local updates enter the test.

[Native records](extra_ten.json.gz) · [Grouping at 23](LAUNCH_CLOCK.md) · [Exact replay](payout_lag.py) · [A different test on command zero](TWO_LINKS.md)

## The recorded comparison

Use command **one**, thresholds 113 and 118, zero shift and route, both receipt priorities separately. After first clearance give N each to 21 and 38. X adds a unit at 10 in the same grant, O does not. The archived N are 40, 60, 80, 100 and 120.

For $N=120$ the marks from 19 on receipts $1,4,\ldots,34$ of 40 are $120,123,\ldots,153$ on both purchases. At 23 count the issues in each completed payout containing the matched payment. The twelve counts are **112121212121** in O and **111111111111** in X. Match the occurrence number on the directed link. No clock resolves the order of entries inside an intake or payout in this test.

Write $f_i$ for the incoming mark at 19 less 122 and $g_j$ for that at 40 less 121. Use the following stationary comparison as a hypothesis, with $0\lt q\lt p$ and both stations in common units.

```math
a_i=pi+qf_i,\qquad b_j=pj+qg_j+\theta .
```

The first adjusted marks are both $-1$, so $\theta=0$ aligns the first receipts. This comparison includes both 20 and 19 as prices and the alternative 79 and 77. In either case the selected twelve receipts at 40 are spaced by $3(p+q)$ exactly. A common lag from **payout completion** at 23 to receipt at 40 transfers this spacing to 23 in the comparison units. If 23 has a stationary conversion from those units to its own clock, the local intervals are equal too. Its different answers in O then constrain a passive detector. Neither constancy of the lag nor a passive detector follows from the spacing at 40 alone. In any strict fit, shift the entire seventh payout to 40 slightly at 23 while holding the endpoint dates fixed. The finite strict margins permit this. All marks and payout sizes survive and the selected launch intervals cease to be equal.

## Sharp ranges

Use strict succession of distinct completed updates at a station and strict elapsed time from each payout to the matched intake. Inside an update all postings can have the same date. No positive minimum step is prescribed. Allow arbitrary handling between updates.

Write $U_i$ for the completed payout at 8 supplying 19's receipt i and $V_j$ for the one at 23 supplying 40's receipt j. In each line below a common lag $\mu$ applies to the stated payments. All lags **strictly between zero and the listed upper bound** are feasible, for every grant and priority, with the same parameter choice in O and X.

| Required common lag | Alignment | Upper bound |
|---|---|---:|
| $V_j$ to 40 for $j=1,4,7,\ldots$ | Free | $3(p+q)$ |
| Same subset | $\theta=0$ | $2p+q$ |
| $V_j$ to 40 for all j | $\theta=0$ or free | $p$ |
| All payments in both directions on 23 and 40 | $\theta=0$ or free | $p/2$ |
| All payments in both directions on 23 and 40 and on 8 and 19 | $\theta=q$ or free | $p/2$ |

**Necessity.** After receipt 1, observer 40 returns to 23, which takes in that return before completing $V_2$ and hence before $V_4$. Thus the lag is less than $b_4-b_1$ on the subset and less than $b_2-b_1=p$ on all payments. If the return has the same lag, twice that lag must fit in p. For aligned first receipts another path runs from 19's receipt 2 to $V_4$, giving $\mu\lt b_4-a_2=2p+q$.

**What a failure of reciprocity would tell us.** For constant incoming lags $\lambda$ on 8 to 19 and $\mu$ on 23 to 40, with no constraint on the returns beyond strict order, the complete criterion is

```math
0<\lambda,\mu<p,\qquad 2q-p<\theta+\lambda-\mu<2q.
```

In fact receipt 2 at 19 sends a return to 8, taken in before $U_3$. This gives $\lambda\lt a_3-a_2=p$. The completed updates also give $U_2\lt V_3$ and $V_j\lt U_j$ with $j=8$ on O and $j=5$ on X. Substitute $U_i=a_i-\lambda$ and $V_j=b_j-\mu$ and use the recorded marks. The replay proves sufficiency below.

At $\theta=0$ and $q\ge p/2$, the exact range for a common incoming lag at 40 **when the lag to 19 also has to be constant** is $0\lt \mu\lt 2(p-q)$. The upper bound is 2 at prices 20 and 19, and 4 at 79 and 77. Indeed choose $\lambda$ strictly between $\mu+2q-p$ and p. At these prices no fixed reciprocal lag on 8 and 19 alone fits this alignment. Even with variable other delays $U_2\lt V_3\lt b_3$ gives $a_2-U_2\gt 2q-p$, while a fixed reciprocal delay on that link would have to be less than $p/2$. This contradiction holds for $q\ge3p/4$.

## How to check sufficiency

Build the graph of completed local updates. The replay recovers their groups using the service recurrence and checks each signed book and each raw mark against the archive. Retain only the succession at each station and the matched payout to intake arrows. A shared service step does not synchronize two observers. A proposed set of fixed dates extends to a strict assignment exactly when every fixed date lies strictly after every dated predecessor. Traverse the graph in order carrying forward the largest assigned predecessor date. For sufficiency insert a sufficiently small positive increment per edge between prescribed dates. The finitely many strict margins allow it. With weak inequalities the same check works for ties.

For the first line take $\theta=(p+2q)\mu/[3(p+q)]$. For the other lines take the listed fixed alignment. A payout supplying a receipt at t with lag $\mu$ occurs at $t-\mu$. For a reciprocal link let the endpoint send its return $p/2-\mu$ after the triggering intake and let the neighbour receive it $p/2$ after that intake. These are the returns numbered by the matching endpoint door, after receipts 1, 4, 7 and so on at 40, and 2, 5, 8 and so on at 19.

Normalize p to 4. In each line every prescribed date is affine separately in $q/p$ and in the fraction of the listed lag limit. The reader checks all corners of the unit square weakly and its centre strictly. Interpolating the corners gives weak inequalities everywhere. Each comparison is a weighted sum of its nonnegative corner values, with all weights positive in the interior and at least one corner positive by the centre test.

For the complete criterion normalize p to 2. Take the independent coordinates $q,\lambda,\mu$ and $d=\theta+\lambda-\mu-(2q-p)$ between zero and two. The dates are affine in these four variables. The replay checks every corner weakly and the centre strictly. The same interpolation proves the claim.

Run **python3 -IBS payout_lag.py**. These are existence and exclusion results for comparisons on the stated records. They do not identify a transfer as a photon or measure a proper duration.
