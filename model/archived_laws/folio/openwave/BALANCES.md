# Predicting a difference between neighbouring clocks

**On one released surplus the terminal sum of squared differences
between neighbouring payment counts, divided by two, averages six
times the number of payments.** When several units queue at a holder,
the amount waiting behind each payment gives an additional measurable
term. The coefficient is fixed by the twelve contacts. No fitted
energy scale enters.

[Why this square is special](ACCOUNT.md) · [New single releases](forecast.json)
· [Three larger releases](balances.json) · [Independent wait reading](LOSS.md)

## 2a · What to measure

Use the [specified service](../SPEC.md) until settlement. Each holder
counts its completed outgoing payments $k_i$. The sender observes its
own balance $q_i$ just before a payment. Define three totals

$$
t=\sum_i k_i,\qquad
B=\sum_{\mathrm{sends}\ i\to j}(q_i-1),\qquad
S=\tfrac12\sum_{\{i,j\}}(k_i-k_j)^2.
$$

Each unordered contact appears once. Read $B$ from sender receipts
and $S$ from terminal payment counts. Both recipients compare the
opening, the send and receipt versions, and the balances. At
settlement the comparison needs no time alignment between homes.
The number $t$ measures total activity. On the single-unit opening
each payment is also the next tick on the followed route.

## 1 · Why the comparison works

Consider the quantities after any completed payment in the registered
service. Put $K=\sum_i q_i k_i$ with the **current** signed balances.
On a send $i\to j$, using values immediately before that payment,

$$
\Delta S=12k_i-\sum_{w\sim i} k_w+6,\qquad
\Delta K=k_j-k_i+q_i-1.
$$

Only the sender's count advances. Hence

$$
M=S-6t+12K-12B,\qquad
\Delta M=12k_j-\sum_{w\sim i}k_w .
$$

The sender is selected before the destination. Conditional on all
previous records and that sender, the mean of this increment is
zero. This works for any predictable choice of eligible sender and
uniform fresh routing. Sorting a finished report in an arbitrary
compatible order would not in general justify that conditional
statement. The [reader](balances.py) reconstructs the registered
priority from the two local version lines.

Both endpoint values of $K$ are zero when all counts start at zero
and the final balances vanish. The [settlement proof](../SPEC.md#settlement-and-dependence-on-order)
gives a geometric tail in blocks of paid steps for each finite
preparation. The absolute stopped terms grow at most quadratically
in the number of payments, so bounded stopping followed by dominated
convergence gives

$$
\mathbb E S_{\rm end}=6\mathbb E t_{\rm end}+12\mathbb E B_{\rm end}.
$$

This is a mean prediction across histories. A path can finish above
or below its sender total. Giving higher-ranked destinations preference
would change the conditional mean. The [triangle control](test_account.py)
checks this explicitly.

## 2b · A fresh comparison at 20 homes

Use [the original opening](RELEASE.md) with one surplus at 0:6
and deficit at 0:10. Here $B=0$ and $K$ equals the active holder's
rank until absorption. Observers 0 and 19 agree on the full chain.
The [first comparison](ACCOUNT.md#a-check-at-absorption) showed an
unusually low sample mean. Before generating the next 512 releases,
fix streams 202612229000 through 202612229511, keep the opening,
coefficients and [model variance](account.py), and retain all paths.

| Releases | Payments | Observed S summed | Predicted sender total | Difference | Difference in model standard errors |
|---|---:|---:|---:|---:|---:|
| Original 256 | 79,348 | 462,739 | 476,088 | −13,349 | −3.17 |
| Fresh 512 | 156,165 | 942,084 | 936,990 | +5,094 | +0.86 |

The first discrepancy did not recur. Both comparisons remain in the
record. The scale is the exact single-trial standard deviation
263.03 times the square root of the sample size for a sum. No normal
tail assumption is needed. At payments 12, 32 and 128 or earlier
absorption, the summed $M$ values on the fresh releases are 397,
457 and 934. The [replay](forecast.py) checks the accumulated
increments against the direct readings at every specified stop.

## 2b · Multiple units on 80 homes

Apply the same coefficients to three existing histories. Start every
home at −24 on tab 0 and the balances shown below, with all other
entries zero. Use the same four answers and priority as in the
[specification](../SPEC.md). Observers 0 and 79 reconcile both copies.
The [reproduction](balances.json) includes the full delivery hashes.

| Stream | Positive balances per home | Payments | B | S | S − 6t | S − 6t − 12B |
|---|---|---:|---:|---:|---:|---:|
| 20270718 | 18 on 2, 6 on 8 | 102,144 | 123,309 | 2,118,371 | 1,505,507 | +25,799 |
| 20270719 | 21 on 2, 3 on 8 | 100,827 | 138,976 | 2,221,525 | 1,616,563 | −51,149 |
| 20270720 | 18 on 2, 6 on 9 | 98,585 | 120,686 | 2,073,301 | 1,481,791 | +33,559 |

Omitting the balance term gives a large error on each history. The
files also record the sum of conditional increment variances along
each trajectory. These are random quantities. The three trajectories
have different openings, and the single-unit standard error above
does not apply.

The observers have measured a relation between counted activity,
the amounts still waiting at each departure and final spatial
differences. To call this physical energy would require an independent
work measurement with one fixed calibration. To infer gravity one
would then need the same measured quantity to predict a range,
bearing or free motion on a calibrated geometry. Neither identification
follows from this identity alone.
