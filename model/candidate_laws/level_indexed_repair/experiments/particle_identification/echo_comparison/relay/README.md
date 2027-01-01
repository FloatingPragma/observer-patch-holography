# Five local echoes put a lower bound on waiting

**2b · Complete Level 4, stock four, seed 1477, ordinary priority.**
Use the [same ten reports](../README.md) at A (0), B (32) and C (781).
If each payment takes a common positive duration $f$ and successive local
operations are strictly ordered, the early routes of 40 payments spend
**over twelve payments' worth more time waiting** than the routes of 42.
The bound uses the observers' own round trips. Their credit rates may vary.

## Which intervals contain round trips?

Write $X_k$ for receipt $k$ on X's clock and $L_X(k)$ for the issue
carrying that exact stamp at the start of the traced route. Several
doors may be paid at the same credit. Match the issue by door and
ordinal. Each duration here runs from that issue to the actual receipt
at the far end. This is a narrower comparison than the earlier test of
possible launch and display windows.

In each block let $R$ sum the first three durations and $S$ the last
two, as in the [report table](../README.md). Collect the endpoints on
each observer's book. The first five intervals below add to $S-R$
in the early block. The next five add to $R-S$ in the late block.

| Block | Start | End | Neighbours returning payments in order | Return credits on the starting book |
|---|---|---|---|---|
| Early | $L_A(2298)$ | $L_A(2301)$ | 7 | 2299 |
| | $A_{2347}$ | $L_A(2349)$ | — | — |
| | $B_{2089}$ | $L_B(2094)$ | 385, 577 | 2091, 2094 |
| | $B_{2118}$ | $B_{2119}$ | — | — |
| | $L_C(663)$ | $C_{665}$ | 146, 782 | 664, 665 |
| Late | $L_A(3351)$ | $L_A(3354)$ | 513, 7, 1025 | 3352, 3353, 3354 |
| | $L_A(3359)$ | $A_{3361}$ | 1025, 513 | 3360, 3361 |
| | $L_B(2825)$ | $B_{2827}$ | 39, 577 | 2826, 2827 |
| | $B_{2833}$ | $B_{2834}$ | 385 | 2834 |
| | $C_{834}$ | $L_C(835)$ | 146 | 835 |

For example B pays 385 after receipt 2090. Observer 385 receives on
2036 and pays B after 2038. B receives on 2091 and pays 577, who
receives and pays back at credit 2109. The second return reaches B on
2094 before B's issue to 39. Ending at 2093 loses this second return.
These are actual payments in causal order. The returning payment need
not be the first display of any particular report.

Each return encloses two flights and a positive local turnaround. Thus
$S-R>10f$ early and $R-S>18f$ late. For the early sums of intermediate
waits $W_S$ and $W_R$, subtract the flights to obtain

$$
W_S-W_R=(S-R)+(42-40)f>12f.
$$

**Unequal flights.** Suppose all the individual flight durations
lie between $m$ and $M$. Before applying those bounds, count the
42 flights of $R$ and the ten in the early echoes positively and
the 40 of $S$ negatively. Three payments occur on both sides.
They are the launches to 7 and 146, and the payment from 782
that reaches C on 665. Cancel those exact tickets. Then
$W_S-W_R>49m-37M$. The sign survives even with individual
variations of up to $6/43$ about a common positive value.

## Can the intervening credits price the wait?

For each intermediate relay count the credits $k$ after learning
the exact mark and before reissuing it. Omit the original sender
and final reader of each report.

| Early routes | $k=0$ | 1 | 2 | 3 | Reissues | Intervening credits |
|---|---:|---:|---:|---:|---:|---:|
| $R$ | 7 | 15 | 17 | 0 | 39 | 49 |
| $S$ | 13 | 14 | 10 | 1 | 38 | 37 |

A shared waiting rule $w(k)=a+bk$ with nonnegative prices predicts
$W_S-W_R=-a-12b$ in these units. This contradicts the positive
lower bound even with the stated variation in flight times. A price
depending on the particular relay or its history remains possible.

The comparisons add durations of separate reports. No alignment of
clock origins or assumption of uniform receipt gaps enters. The payment
price is a hypothesis. The lower bound does not determine a distance,
a gravitational delay or a physical time per credit.

Run `python -IB relay/check.py` from the parent directory in the native
model environment. The [reader](check.py) verifies the payment archive,
all ten exact routes, the endpoint identities and the enclosed returns.
