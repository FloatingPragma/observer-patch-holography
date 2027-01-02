# Six steady controls time four return routes

**2a and 2b · OW-03 clock calibration · Level-indexed repair v0.1.** On each bounded Level 202 patch, six constant-phase releases suffice to calibrate the clock used in the [two-bill prediction](../README.md). The same calibration predicts **which of U's intakes receives a particular return** on four routes through [H and Y](../travel/README.md). All 360 return comparisons outside the six controls agree on each patch. The time includes local response. The calculation uses other observers' records, including later ones, and assumes repeatable handling and flight times.

[Observer books](../../../passive.json.gz) · [Reader](read.py) · [Timing model](../../../DOORS.md) · [Clock transfer on launched signals](../../../PULSE_RATES.md)

## What is predicted

U (65180) counts intakes, groups of incoming payments before the next issues. At intake 11 U hears from P for the sixth time. From there take U's **next** issue to C. At each subsequent receiver take the first issue to the next named observer after receiving the payment. Identify each transfer by both endpoints, directed ordinal and carried marks. The final ticket is an issue by C. Hide U's book after the first issue to C until the estimates are fixed.

Use C = 65183, X = 65176, H = 65165, V = 65166, Y = 65163 and D = 65178. These are existing payments. No new tag, command or routing rule is applied. Some paths can terminate on the same ticket.

| Path | Handling and flight in clock gaps | Predicted and observed intake at U, with number of openings in parentheses |
|---|---:|---|
| U C X H X C U | 3 | 15 (22), 16 (48), 17 (20), 18 (6) |
| U C D Y D C U | 3 | 15 (40), 16 (33), 17 (2), 18 (21) |
| U C X H V Y D C U | 4 | 15 (5), 16 (12), 17 (37), 18 (36), 20 (6) |
| U C D Y V H X C U | 4 | 15 (6), 16 (18), 17 (31), 18 (32), 20 (9) |

Each line counts 96 preparations per patch. Reversing receipt priority reverses each intake and preserves the issues on all 31 books. We count that comparison once. This is a retrospective test on known histories. The reader withholds records during prediction. The route selection and analysis used the archive.

## Transferring a clock

Give each intake one date, increasing strictly in each local book. For each matched payment from intake $i$ at $x$ to intake $j$ at $y$, require

$$
t_y(j)-t_x(i)=h_x(I_i)+f_{xy}.
$$

The positive wait $h$ depends on the sender and the unordered set of its payers, including outside payers. The positive flight time $f$ depends on direction. Within one patch assume these functions transfer between preparations. Ignore payload and earlier history in assigning the durations. Dates are private to a run. Matching arrivals within one intake is a timing assumption. The reversal test alone does not establish it.

Train on openings 0, 3, 4, 5, 6 and 7, the first six with **both bills equal to six**. Use the first 80 intakes of the [31 observers within four links of U](../../../paired_arrival/README.md). Eliminate dates inside each run by following a spanning tree of payment matches and equating path sums whenever two paths meet. Pool only the resulting constraints on waits and flights. On the first patch 16,973 payments give 147 independent equations in 239 variables. On the second 16,971 give 140 in 234. The reader checks equalities by exact integer elimination. Equal positive times for all waits and flights give one consistent assignment with room for every intervening intake in the compared records.

Define $\Delta$ by the first U S U return on control 0, with S = 65171. In each of the 96 releases U hears from P (65157) and S alternately. Each of the first 21 gaps has a two-payment return through S or P. **For every signature used, the six controls force the sum for that return to equal $\Delta$.** The reader checks that the alternating routes continue and that their signatures are covered. This fixes S halfway through a P period $T=2\Delta$ on this domain. No equality of individual receipt durations is used. On the lowest nonnegative frequency branch the [measured phase step](../README.md) therefore gives $\omega=\pi g/T$ with the same $T$ for the two changing rates and the steady controls. Sampling still permits shifts by $4\pi m/T$ for integer $m$.

## Accounting for the waits

The first U issue to C follows intake $b=11,12,13$ on 40, 54 and 2 releases respectively. Every route has a sum of handling and flight times fixed by the same control equations, shown in the middle column. There can also be **whole intakes between receiving and issuing**. If a station receives at intake $j$ and does not pay the next neighbour until intake $k$, account for the intervening duration separately.

For each such wait, join the two intakes by a path of matched payments among the 31 observers. Add times along arrows and subtract against them. These paths use no U entry from intake 11 onward. Reduce that signed sum against the control equations. In every instance it equals $(k-j)\Delta$. The reader needs other books through intake 42 for this check. Stopping at 24 leaves 12 of the 384 route comparisons per patch without this certificate in our search. That is a limit of the search.

For example, the route via H and back has six transfers. Its return must land on intake $b+3+\sum(k-j)$ while the clock returns continue. All four predictions use this same rule with the corresponding middle column. Taking the next C ticket instead misses every forecast. Keeping the actual departure but omitting the intervening waits gets **40 of 384** right. Only 24 of the 384 comparisons on a patch involve the calibration preparations.

## What remains ambiguous

* The readings constrain total passage times. Moving a small positive amount from every outgoing flight at one site to that site's handling time preserves all these sums. The books do not separate a vacuum flight from processing at the sender.
* If handling also depends on the preceding intake, U can respond differently to **P alone followed by S alone**. That sequence occurs on none of the six controls through intake 80. It occurs 13 times on the five quarter-turn releases at intake ends 9 through 19. Such a delay is unconstrained by training. Whether other receipts constrain it on the changed releases is a separate test.
* The paths measure elapsed returns of ordinary payments. No freely propagating material carrier has been identified on them. The clock has no independently measured physical second or action scale. The bills count available work. They still need an independent link to the rest energy of the same released signal.

Run `python3 -IBS read.py` here after the [purchase replay](../check.py). The check uses only the standard library.
