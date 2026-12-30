# Opposite periodic drives give different gains on the received crest

**At its eighteenth clock mark, observer 63152 received one payment on drive A, none on drive B and one on the steady drive C.** The input at every mark satisfies A+B=2C. The measured output at that mark gives one on the left and two on the right. All three drives deliver the same forty grants, and every outlet gets the same integrated work. Keeping the dates reveals a nonlinear response of this mounted count detector. [Local books](books.json.gz) · [Registration](PLAN.md)

## 2a and 2b · A physical input with a measured period

Open the ring at the same actual 62737 crest intake as the [clocked impulse experiment](../README.md). Use the genuine and blank preparations on both surveyed histories. Give the feeder 62737 its own clock by purchasing complete turns of 63112, its original clock payer. Ground the clock payments after the receivers sign. The feeder now buys a three-door turn each time it wishes to send one grant into ring station 62832. Its two off-ring deposits are retired. The following entries are the numbers of real ring-facing payments after each successive mark on the feeder's clock, before the next ring service opportunity.

| Program | Payments at four successive marks | Total over ten periods |
|---|---|---:|
| A | 2, 1, 0, 1 | 40 |
| B | 0, 1, 2, 1 | 40 |
| C | 1, 1, 1, 1 | 40 |
| Zero control | 0, 0, 0, 0 | 0 |

The three motors run for 80 marks, including 40 after the drive ends, at a cost of 720 clock grants per trial. A, B and C each cost 120 feeder grants. On every run, 62834 and 63152 independently date science receipts on their clocks from 62845 and 63159. The two parity programs offer each side of the ring the same service as in the impulse experiment. Source and detector clocks use the laboratory's common interval. Their tick counts do not fix those intervals in seconds.

**Same gross payments, different available input.** On a second mount the feeder buys two turns on each of the forty drive marks in *every* trial, including the zero control. After both paid inputs arrive at 62832, withdraw the unwanted amount into custody *before any ring worker may issue*. Thus A, B and C have exactly the same incoming contact schedule and 240-grant feeder budget; each parks forty of the eighty deposited units. Their available grants at the common service cuts still obey A+B=2C mark for mark. In each program both cashiers' entire new compact words match the corresponding variable-feeder trial. This checks the timing of the available input while holding the gross source contacts fixed. [Native acquisition](acquire.py)

## A midpoint test requiring no fitted transfer function

For an affine receiver with any fixed initial background, the output to these opposite deviations from C must obey A+B=2C in every registered bin. This holds for arbitrary time dependence, spatial asymmetry and memory in the linear part. At every exterior payee, summing all 80 marks first gives the correct equality. Relative to the zero drive, A, B and C each buy exactly $(18,7,3,2,3,7)$ across the six exterior stations. All ring stocks finish at one.

| Genuine crest, original ring service | Cashier | First failed mark | Counts A, B, C | Four-mark sum of A+B−2C |
|---|---|---:|---|---:|
| Even sites first | 62834 | 24 | 1, 0, 1 | 0 |
| Even sites first | 63152 | 18 | 1, 0, 1 | +4 |
| Odd sites first | 62834 | 37 | 1, 0, 1 | −4i |
| Odd sites first | 63152 | 35 | 1, 0, 1 | 0 |

The last column weights each count on mark $t$ by $i^t$ and adds it to the total. A zero there can conceal a failure at an individual mark. Both finite source cross-checks and both feeder implementations give the table. The blank preparation also fails the affine comparison. An affine fit to the three complex coefficients at a payee with a defect of magnitude four must miss at least one coefficient by at least one count, by the triangle inequality. The result uses finite, ten-period drives followed through clearance. The quarter-cycle sums are directly computed from paid records; they do not require a steady-state sinusoidal approximation. [Independent reader](read.py)

One linear susceptibility taking **these available-work histories** into **these two cashier counts** cannot explain all three drives on this apparatus. This limits the interpretation of its static pole and of a single driven/DC ratio inferred from it. Nonlinear detection of a free field, finer source or receiver observables, and the observed preparation-dependent steering remain possible. Identifying the grant history with an affine amplitude and each clock-gated count with its squared norm also violates an exact midpoint inequality. [Squared-amplitude test](SQUARE_LAW.md) Mechanical energy, the period in proper-time units and a free field's dispersion were not calibrated by this test. [Conditional single-pole comparison](../../SourceAndField.lean)

Run `python3 -IBS read.py` for the archive check and `python3 -IB acquire.py` to reproduce all 64 native exposures.
