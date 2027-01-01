# Can a count of the records supply the clock?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** Six purchases exclude every fixed nonnegative sum over signed entry types as a way to reproduce the six timing ratios below. Five constraints at a time always fit. Counting the longest chain of payments reproduces the ratios in all 48 [matched purchases](PEER.md). This is a distinction between two readings of the same records. The physical duration of a handoff and the final law remain open.

## What observers compare

Use the [test at 54](ORDER.md). Write $E=[55,63]_{54}$ and $T=[55,79]_{54}$. In each of these purchases the first-service equations imply $8T=nE$ even allowing signed launch and arrival costs for each ordered intake list. Prices are specific to a purchase. The calculation uses the payment past of 54[79] and omits all timing equations involving 81 or 112.

| Opening and extra buyers | $n$ | Coefficient $c$ |
|---|---:|---:|
| A with 12, 25 | 36 | 1 |
| A with 25, 27 | 36 | −1 |
| A with 31, 31 | 35 | 1 |
| A with 46, 71 | 36 | −1 |
| B with 27, 31, 50 | 34 | −3 |
| B with 31, 46, 50 | 34 | 3 |

Bernhard's [outside count comparison](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/OUTSIDE.md) tests nonnegative receipt weights at 131 and 170. Here both issues and receipts can contribute. The [two-way count at 77 and 106](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/pendulum/README.md) suggests a general test. At a stop, take its full signed history, following receipts to matching issues and including the stop. Give every type $k$ a fixed nonnegative weight. The type identifies the recording home, whether it received or paid, and the other party. Sum the weights, counting each entry once even if two paths reach it. This allows different weights for both ends of a payment, for each direction and for every contact in these books. It includes a clock counting only local receipts. Require a positive early advance on each purchase. A change of offset or a positive rescaling of the clock within one purchase leaves its ratio unchanged.

## A six-row certificate

For each type $k$ let $e_{ik}$ and $t_{ik}$ be its additional counts in the early and long intervals of row $i$. Let $r_{ik}=8t_{ik}-n_i e_{ik}$. The [integer check](chains.py) gives, separately for **all 952 types** appearing in these increments,

$$
2\sum_i c_i r_{ik}\ \ge\ e_{3k}.
$$

The sum on the left is positive for 686 types. Multiply by the weights and add over $k$. Six correct ratios would give zero on the left, while row three must advance. The replay supplies six sets of nonnegative integer weights, each reproducing all but its omitted row with a positive early advance on all six. This proves irreducibility for these rows. There could be a smaller obstruction on other preparations.

The best possible worst absolute error in $T/E$ lies **between 0.007005 and 0.007006**. For the lower bound substitute

$$
d=(5914865,-5914865,6233236,-6140908,-20443993,20443993).
$$

The same columns satisfy $10^6\sum_i d_i r_{ik}\ge 8\cdot7005\sum_i |d_i|e_{ik}$, strictly whenever the right side is positive. If all errors were at most $7005/10^6$, weighting and summing would contradict the triangle inequality. The seven weights in `NEAR` give the upper bound. The search used numerical optimization. All checks of the bounds use integers.

## What one extra bit can do

Let the price also see whether the immediately preceding entry at that home was a receipt. Initialize the bit to zero at the purchase boundary. Give unit weight to the following transitions and zero to all others.

* A receipt followed by a payment on 16→7, 209→166, 176→221 or 114→83.
* A zero bit followed by a receipt at 40 from 23, at 221 from 270 or at 1 from 2.

This choice was fitted on the six rows. It gives $E=8$ and $T=n$ on all six. In this class a single bit of local history suffices for exact agreement on those rows. This is a statement about reading stored histories. It gives no memory bound for a distributed implementation.

The further check matters. The counter agrees at the matched sender and receiver stops on all 48 purchases. Yet it gets the interval ratio on just **21 of 48**, including the fitted six. The totals are 11 of 20 on A, 4 of 11 on A with the additional unit at 46 and 6 of 17 on B. Agreement between observers alone leaves the wrong ratios possible.

## A count that transfers

Use the existing [longest handoff chain](../../../../../openRSI/switch/transit/intake/dial/returns/chain/README.md). Begin at zero at the marked purchase. On issue forward the local count. On receipt of $h$ keep the larger of the local value and $h+1$. The computations use compared books after disclosure. Online use would need an extra transmitted count.

On all 48 purchases, remove every payment path through 81 or 112 for the calculation at 54. Separately remove every path through 54 or 75 for the calculation at 112. The remaining records give the same numbers as the full histories at the indicated stops.

| At 54 | At 112 | Count | Full reading at 81 |
|---|---|---:|---|
| 55 | 22 | 41 | 42 at 34 |
| 63 | — | 57 | — |
| 79 | 37 | $41+2n$ | $42+2n$ at 51 |

Here $n$ takes values 33 through 36. The matches at 81 use both payers. The two calculations may share intermediaries. In the full histories, every retained first-service arrow in the timing test at 54 advances this count by one. This explains why the ratios agree when the equations fix them. A path count can stand still on successive local entries and can miss later service inside a long run. Agreement on these intervals leaves those other readings open.

## What happens if the count starts later?

As in the [four path comparison](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/ELEVEN.md), begin again at the first event of each interval. Count only paths from there to the second event. On all 48 books the unrestricted counts at 54 are $16,2n,2n-16$ for the early, whole and remaining intervals. The long counts at 112 and 81 are each $2n$.

After withholding 54 and 75, the counts at 112 and 81 stay at $2n$. After withholding 81 and 112, the counts at 54 become **$14,2n-2,2n-16$**. Thus a test of the two differences from the purchase boundary misses a loss of two payments when the paths must begin at 54[55]. Whether the observers can use paths through the opposite pair matters.

## What fixes the difference between the two senders?

Both launches at 112 follow single receipts from 149. Write $L=[22,37]_{112}$ and $g=L-T$. At 81 both closes receive 54 then 112. With both pairs of repeatable delays, subtraction immediately gives $L=T=[34,51]_{81}$. That argument uses the very delivery one would like to predict.

Keep the records, but **remove the timing equation for 112[37] to 81[51] on every one of the 48 purchases**. Keep the other first-service equations through settlement. This test is retrospective and uses a larger set of comparisons than the timing test at 54.

1. With prices specific to each purchase even a constant delay per directed contact leaves $g$ free on each of the 48. A positive equal-delay assignment extends to the strict order. The nonzero residual after elimination therefore allows a small shift of either sign.
2. Now use one set of directed prices and signed handling adjustments for full ordered intake lists across the 48 purchases. Allow a separate origin for every connected component in each purchase. The equations identify a common $E$, give $8T_i=n_i E$ and force $g_i=g_j$ for every pair. They still leave the common $g$ free. Thus a change in the interval at 112 obeys $8(L_i-L_j)=(n_i-n_j)E$ even before fixing the offset.
3. Add just one further purchase using the same parameters. In each row below 112[37] pays into 81[52]. First omit the equation for that payment. Then include it. No equation for any of the 48 withheld deliveries is restored.

| Additional purchase | Payers at 81[52] | Without the additional equation | Including it |
|---|---|---|---|
| A with 0, 12 | 108 and 112 | Free | $g=0$ |
| A with 0, 14 | 108 and 112 | Free | $g=0$ |
| B with 12, 50 | 108 and 112 | Free | $g=0$ |
| A with 0, 25 | 112 | Free | Free |

The [miss on B](ORDER.md) supplies a useful comparison precisely because its meeting differs. In the first three rows the two senders must agree on the span, and the two retained payments from 54 fix the span at 81 too. This is a closure under the stated transfer assumption. The four purchases were chosen retrospectively. Other traffic changes with the grants. These cases do not prove that the presence of 108 alone suffices.

For each purchase the replay subtracts the receiving adjustment from every event date, cancels the local origins and retains the linear equations around closed paths. The endpoint kinds on each interval agree, so the subtracted terms cancel there. With shared prices, take the union of the path equations, keeping the event dates separate. The common equal-delay assignment supplies strict feasibility across purchases. No physical clock measurements establish transfer of these costs. An independent comparison of the two sender intervals remains the test.

## A change of dates that preserves the records

An [explicit check](chains.py) locates the common mismatch in the 48 original purchases. In each, move the following 17 closes together by a small amount $d$.

| Home | Lifetime receipt numbers |
|---|---|
| 233 | 2, 3, 5, 6, 7 |
| 186 | 13, 14 |
| 145 | 19 |
| 149 | 20 |
| 112 | 37 |
| 280 | 2, 4, 5 |
| 284 | 2, 3, 4 |
| 237 | 4 |

After the omission, the only matches crossing this set are four entering on 186→233 and two leaving on 280→231. Every retained match on either contact crosses in the indicated direction. Raise the first directed price by $d$ and lower the second by $d$ across all 48. This preserves every retained equation and, for sufficiently small changes, every strict order. It shifts $L-T$ by $d$ with $T$ and $E$ unchanged. The example works already with directed prices alone and persists in every larger family containing that assignment.

The pooled comparison uses a calibration purchase where the **same hop** from 112[37] to 81 is timed. On A with 31 and 50 that payment is alone at 81[50]. Its equation also fixes the common mismatch when included and leaves it free when omitted. Thus a second payer in that intake is unnecessary. The comparison still assumes prices transfer between purchases.

The [new single purchase test](LAUNCH.md) changes the exits earlier on the path and keeps all prices within a purchase. It identifies exactly which two additional delays would have to be compared.

Run **python -IBS chains.py** for the full check, including the wider test of the report at 112. The replay uses the archives of the [earlier comparison](PEER.md).
