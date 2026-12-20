# What the next appointments and closing loads reveal

**Every feedback coefficient allowed by the first three Reply starts
predicts all 140 local appointment lists on the last three.** In the
held comparison, the three matched Thread runs gave **the same closing
loads and meter readings** as Reply despite changes of order. The
conditional load forecasts differ. The small differences in realized
prediction error give no clear preference for Reply over Thread.

[Plan](PLAN.md) · [Deliveries](receipts.json) · [Reader](forecast.py)
· [All comparisons](forecast.json) · [Checks](test_forecast.py)

## 1 · Records and timing

Use the complete L0 deliveries to 0, checked against 19 at seal, for
all six starts of each law. Each has 20 homes. Forecast one write
ahead on that law's own preceding records, including the other
homes' reports. The interval on each origin's reference clock is
$\pi/(6\ln 3)$. This is retrospective prediction from a sealed
delivery. It does not assume 0 received every report live. The
[local test](LOCAL.md) asks what one home can tell with less input.

Start after the first active close and stop before the last. Both
laws had 1, 1, 12, 3, 4 and 3 active writes. Starts 1990001 and
1990002 have no next active write to predict. The first order uses
the ballot alone. Hold every prediction fixed before using the next
order, next openings or next outcomes. The charge and prior read
groups always refer to the preceding close.

## 2a · Recovering the coefficient

At each seam use the previous load difference $d$, closing reading
$c$ oriented at the first home, and prior hand reports $h_i,h_j$,
zero on no read. The score is $A-bB$ with $A=dc-|d|/2$ and
$b\ge0$. The two candidate slopes are

* $B=|d|(h_i+h_j)$ for the same response to both signs of charge,
* $B=d(h_j-h_i)$ for the reversed response on vacancies.

At $b=0$ both reduce to Thread. For each observed adjacent pair
of slots $e,f$ intersect the constraints
$A_e-A_f\ge b(B_e-B_f)$. Require strict inequality whenever a tie
would reverse the observed order. Use exact rationals for the
recorded binary meter values. The bounds below are rounded. Exact
fractions, open endpoints and witness slots are in the results.

| Delivery | Starts | Adjacent comparisons | Same response | Reversed on vacancies |
|---|---|---:|---|---|
| Reply | 1990001–3 | 440 | (0.394357, 0.507246) | Empty |
| Reply | 1990004–6 | 280 | (0.342313, 0.512898] | Empty |
| Thread | 1990001–3 | 440 | [0, 0.034174) | [0, 0.034174) |
| Thread | 1990004–6 | 280 | [0, 0.029253) | [0, 0.110105) |

Only 1990003 constrains the first Reply interval. Home 6 on write
2 puts 16 before 15, setting its lower bound. Home 16 on write 11
puts 11 before 7, setting its upper bound. The **whole** interval
lies strictly inside the one from the held starts. Thus every fitted
coefficient gives the same held orders and means, since reordering
disjoint contacts leaves their updates unchanged. The data do not
identify exactly $b=1/2$. On the held Reply inputs at the registered
coefficients, Thread misses four lists and the reversed rule misses
ten. On the held Thread inputs, Reply misses four and the reversed
rule misses eleven. Each law reproduces every list on its own runs.
Independent outward rankings at each home also check the interval
endpoints.

## 2a · Predicting what remains at close

For each model rank the next contacts using only the preceding
reports. At each scheduled contact replace both predicted loads by
their average. A fresh fair split has this conditional mean for
every incoming pair. Linearity therefore gives the exact next
expected loads under the stated model even when the inputs become
correlated. This calculation forecasts measured records. All scored
outcomes come from the original settlements.

The table scores Reply deliveries. R uses Reply, T uses Thread and
O uses the reversed rule at $b=1/2$. Loss is the sum of squared
closing-load errors. Separation is the sum of squared differences
of the R and T predictions. Counts are home readings, with no
independence assumption.

| Start | Readings | R loss | T loss | O loss | R–T separation | R loss without prior read | T loss without prior read |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1990001 | 0 | — | — | — | — | — | — |
| 1990002 | 0 | — | — | — | — | — | — |
| 1990003 | 220 | 16.30086 | 16.27793 | 16.18137 | 0.35222 | 13.06937 | 13.15640 |
| 1990004 | 40 | 5.06948 | 5.16470 | 5.11454 | 0.08301 | 2.92872 | 2.96729 |
| 1990005 | 60 | 3.58041 | 3.60763 | 4.19040 | 0.06995 | 2.23201 | 2.26100 |
| 1990006 | 40 | 3.11133 | 3.03320 | 3.75391 | 0.01562 | 2.96094 | 2.87109 |
| **Held total** | **140** | **11.76122** | **11.80553** | **13.05884** | **0.16858** | **8.12166** | **8.09939** |

### Where the feedback changes a forecast

On the held Reply histories the R and T predictions differ on 32
of 140 readings. Of those, 29 have the **same** predicted local
list because a changed order elsewhere can affect incoming loads.
The rows below overlap across different groupings.

| Group before the forecast | Readings | Changed means | R loss | T loss | O loss |
|---|---:|---:|---:|---:|---:|
| Prior minus hand | 32 | 10 | 1.58170 | 1.62119 | 1.93505 |
| Prior plus hand | 12 | 5 | 2.05786 | 2.08496 | 2.59839 |
| No prior read | 96 | 17 | 8.12166 | 8.09939 | 8.52541 |
| Vacancy | 11 | 4 | 0.12984 | 0.15175 | 0.10109 |
| Double | 15 | 5 | 2.28660 | 2.16203 | 2.40767 |
| R and T give different local lists | 4 | 3 | 0.46313 | 0.53735 | 0.49542 |
| R and T give identical local lists | 136 | 29 | 11.29809 | 11.26818 | 12.56342 |

The realized R loss is the actual squared noise about its prediction.
As a separate check, propagate each odd split's $\pm1/2$ deviation
with opposite signs at the two homes through all later averaging
maps. Their sum recovers the observed residual exactly. The sum of
their individual squared contributions is 13.66758 on the held
Reply histories. This is a realized sum of conditional variances
along the contacts. It is not a standard error for the loss
difference. [Tests](test_forecast.py) check the backward computation
by a forward calculation in a separate legal ordering.

On the Thread deliveries the first three starts give T loss 15.86016
versus R loss 17.54074. On the last three T loss is 11.80553 versus
R loss 11.76122. The same held direction of this small difference on
both laws limits the interpretation. Full per-start results include
both controls. Arrays are ordered R, T, O. `misses` counts different
local lists, `separation` and `changed_means` compare to the law
that produced the delivery.

## 2b · One matched relay on 1990003

The first order difference comes on write 2. At 6 the list is
(0,16,15) in Reply and (0,15,16) in Thread. Both runs still give
the same closing loads, hand reports and meters through 2.

On close 2, home 5 reads minus. It and neighbors 1 and 15 are
singles, while 19 holds a double. The reading from 5 to 19 is
−0.417870. The score of meeting 19 goes from −0.082130 under T to
+0.417870 under R. The other two scores are zero. On write 3,
home 5 therefore meets (19,1,15) in Reply and (1,15,19) in Thread.
The third openings agree. The following words are recorded at 5.

| Law | Words in appointment order | Closing load at 1 | Closing report on 1–5 | Next opening mean on 1–5 |
|---|---|---:|---:|---:|
| Reply | 52, 68, 40 | 2 | −1.61471 | −0.88758 |
| Thread | 40, 40, 52 | 1 | −2.61471 | −1.88758 |

Word 52 receives the double from 19. Word 68 passes it to 1. The
receiver at 1 had no prior hand read and meets (0,5,2) in both.
Its predicted closing mean is 1.125 under R and 1.0625 under T.
The later meter differences use paired draws on a single start.
This is a comparison of two laws. The hand preparation was not
independently varied here.

On 1990004–6 the order differs on write 2 in each matched pair.
No closing load, hand report or meter differs through settlement.
The evidence distinguishes the appointment rule. It leaves the
size and repeatability of a separate body's response unresolved.

## Reproduce

From the repository root with the pinned [receipt files](receipts.json)

~~~sh
python -m model.candidate_laws.unison_reply.forecast
python -m pytest -q model/candidate_laws/unison_reply/test_forecast.py
~~~
