# The longer source interval can be shorter on the receiver’s pilot

Observer 1091 made 88,226 launches between the first two receipts at 195 and 88,227 between the next two. With immediate source funding, 195 counted **two fewer pilot marks** in the second interval. After four extra turns of the same pilot before each grant, it counted **two more**. The source ordinal of each hit and every science notebook agree across the runs. [Pre-acquisition forecast](PLAN.md) · [Signed books](books.json.gz) · [Cold reader](read.py)

### 2a · Three arrivals in a continuing notebook

Resume the guide just before launch 1,706,436. Observer 152 pays its three neighbours in turn from a separate budget. Permit one of its issues before every science payment. Supply the next grant at 1091 after the previous one clears. Vary the wait before each grant from zero to three or four extra full turns of 152. Keep the same doors, hold all exterior deposits and leave the receiver open throughout all 176,454 launches. A final full pilot turn closes the last arrival’s bin. A run with no motor checks the undisturbed science.

All four runs deliver science grants to 195 at source ordinals **1,706,436, 1,794,662 and 1,882,889**, with no other science arrivals between. In the three clocked runs, removing 152's payments from every book leaves the exact science-only books. Every motor job has its signed receipt. Each entry in the table is read at 195, which recognizes 152 at a different door from the science source.

| Extra pilot turns before each grant | Pilot marks already heard at the three arrivals | Marks between successive arrivals |
| --- | --- | --- |
| 0 | 5, 119,135, 238,263 | 119,130 then 119,128 |
| 3 | 8, 383,816, 767,625 | 383,808 then 383,809 |
| 4 | 9, 472,043, 944,079 | 472,034 then 472,036 |

The earlier full-turn cost survey predicts 14, 357,404 and 714,789 cumulative science payments through these hits. Starting with its door to 195, 152 sends one mark on issues 1, 4, 7, and so forth. This predicts the three pilot readings from the admission rule and the cumulative work before opening these new books. The cold reader traces all releases, matches all tickets and checks every projected book. The native driver grants, permits or holds work; the reference law’s unchanged payment routine performs every transfer. [Native acquisition](acquire.py) · [Permission schedule](continuous.c)

### 2b · Which duration comparison survives the unknown phases?

Measure time in one interval between uniform pilot marks. A science arrival after mark b and before b+1 has date b+e with 0<e<1. The second elapsed interval minus the first is the difference of their mark counts plus e₃−2e₂+e₁. This correction lies strictly between −2 and +2. With immediate admission the second interval must be shorter. With four extra turns it must be longer. The two conclusions require uniform marks within the relevant run and allow a different scale or origin between runs.

With three extra turns the mark advantage is only one. Setting all three phases to one half keeps that positive. Giving the middle arrival phase 0.9 and each outer arrival phase 0.1 makes it negative. A monotone change of dates within those distinct pilot bins can realize either assignment while preserving every ticket order. Without a bound on pilot drift only the recorded mark counts carry across this comparison. The funding, service opportunities and cadence are supplied; the experiment gives a clock comparison for a driven apparatus.

Run `python3 -IBS read.py` to check the stored science and pilot books. Run `python3 -IB acquire.py` with NumPy and a C compiler to reproduce all four native campaigns.
