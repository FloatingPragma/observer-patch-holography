# Two payer receipts can arrive in one intake

**2a/2b · OW-03 and OW-30.** In the [single-grant trials](../README.md),
choose the reader U on the funded arm. Starting at release, count payments
from primary P and intervening payer S, adding two when both pay together.
Call the total $N$. Without reading companion C's slot, predict that C
paid at this intake exactly when $N$ is odd.

This retrospective comparison matches **18,176 of 18,176** intakes.
Counting one per intake misses 256. Both counts use only U's own book.
They give different answers on the first of two successive triples on
complete Level 5. The [earlier timing forecast](../DETOUR.md) gets the
same answers with a blank calibration. The payment count needs no such
calibration. It does not measure a physical duration.

| U on the funded arm | Copies | Intakes each | Last two $N$ |
|---|---:|---:|---|
| [Earlier continuations](../CLOCK.md), regular | 896 | 16 | 15, 16 |
| 2018, fourth release | 128 | 13 | 13, 15 |
| 2018, third release | 128 | 17 | 17, 19 |

## Which count respects the contacts?

Use 2018 as U, 1973 as P, 2023 as S and 2041 as C. Give 2046 one grant.
Number each observer's intakes from one in the original book. At release
U has $i=5$ or $7$ intakes for the third or fourth appointment. An arrow
starts at the intake preceding an issue and ends at its matched receipt.
Match by direction, ordinal and payload. Each arrow strictly increases the
date, including handling. For every matched U–P contact in all three rows,

* when U pays P, P's receiving intake is $i+N+1$ using $N$ at issue,
* when P pays U, P's preceding intake is $i+N$ using $N$ at receipt.

For each detour let $d=20$ on the third release and $18$ on the fourth.
The following test uses **only order** on the arrows. Try equal increments
for P's intake count, of unknown size $a>0$ in U's units. At U give each
ordinary intake one unit and each of the two intakes with both P and S
the same positive weight $h$. Use arbitrary clock origins.

| Three contacts | Consequence |
|---|---|
| $P_{d-3}\to U_{d-3}$, $U_d\to P_{d+1}$, $P_{d+4}\to U_{d+2}$ | $4a>3$ and $3a<2h$ |
| $U_{d-8}\to P_{d-7}$, $P_{d-1}\to U_{d-1}$, $U_{d+2}\to P_{d+5}$ | $6a<7$ and $6a>1+2h$ |

For example the first three contacts put U's first interval strictly
inside P's and P's second interval strictly inside U's. In the
[three-reply comparison](../../../../../../../../../../../../openRSI/thermal/shells/THREE.md)
the fraction from the first to the middle date must therefore be larger
at P. Intake counts give $4/7<3/5$, the wrong sign.

Together the rows imply $9/8<h<3$. **Two is the only possible integer
weight.** It works on every U–P arrow. Give U the date $i+N$ and P the
date of its intake number minus half. Both directions then take half a
unit. This is one assignment on these two books. No constant delay was
assumed to obtain the bound. Real weights near two still respect the
strict orders, and a nonlinear P clock can change the bounds.

## What fixed delays would cost

Instead keep one unit per U intake and allow any strictly increasing P
dates in the same units. For a direct exchange the outward and return
lags sum to one. For each $j=d,d+1$, U at $j$ reaches P at some $k$
and U at $j+1$ receives P's payment from $k+1$. The sum of those two
lags is $1-(t_P(k+1)-t_P(k))$. Hence the two directional delay ranges
must sum to at least the larger of these two positive P gaps. Both
directions cannot be constant. There is no positive numerical floor
from these contacts alone. Put every outward arrival half a unit after
its U mark and both delayed P departures an arbitrarily small positive
gap later. Insert unused P marks in order. This attains that gap as the
entire range on the return direction.

## Where the comparison breaks

Run the same contact equations on the first ten intakes of both readers
in all 2,048 purchases, using the continuations without purchases. Both
equations hold together on 3,072 of 4,096 reader records. They fail as
a pair precisely on the first reader when the second supplier is funded.

With both grants, the second reader still gets every companion bit from
$N$. At the first reader the [first change](../crossing/README.md) is
at $m=4,6,8$ in 64, 256, 192 copies. The payment count misses exactly
$m,m+1,m+2$ on each. When reached, the first wrong clock group is at
$m+3$. P and S arrive together and the payment count is right again
through intake ten. Counting intakes stays wrong. This is a control on
the single-arm result. Changes beyond ten have not been tested here.

Run **python3 -IBS read.py** here. The scans repeat each preparation.
The [reader](read.py) checks the four archived continuations and original
cuts. No work-to-energy conversion or universal clock follows.
