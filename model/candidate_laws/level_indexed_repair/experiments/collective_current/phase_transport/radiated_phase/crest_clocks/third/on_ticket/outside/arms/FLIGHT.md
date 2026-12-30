# How much time can the five first deliveries take?

**The two groups each put the five deliveries inside two opening intervals.** Under [repeatable local passage times](README.md#why-the-inference-works), the time per work unit is less than 0.48965 opening intervals. There is a sharper ceiling if the two directions of one contact repeat across changes in traffic and exit choice. It is $\sqrt{18/193}$, about 0.305392. That extra condition needs its own test.

This calculation uses level-indexed repair v0.1. The final law remains open. [Test plan](FLIGHT_PLAN.md) · [Unmarked books](flights.json.gz) · [Two clock readers](flight.py) · [Price calculation](price.py)

## 2a · One pair of endpoints and two different splits

Take the [five first deliveries](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/README.md) in windows 55 and 59 at traffic radius 52. The original timing used receipts from P at F. The [wider books](../README.md) challenge a uniform clock of that kind. Here each group uses the interval between F's first and second issues to its own listener. Denote that opening by T in the respective measurement.

F is 62737, P is 63112 and R is 62742. Neither group contains a station on the three prepared launch paths. After the launch there is ordinary service. The supplied labels change no signed entries. Using the unmarked intervals for the labelled payments assumes no timing effect from the labels. The reader matches the common books through settlement and reruns the original first-delivery and purchase checks.

| F payment ordinal | Entry paying P | Entry paying R |
| --- | ---: | ---: |
| 8 | 46 | 47 |
| 9 | 50 | 52 |
| 10 | 58 | 59 |

The eighth payments share one issue run. So do the tenths. The ninth payments have a receipt between them at F entry 51. The P group counts 2 then 6 signed passages. The R group counts 4 then 4. **Their middle marks are different events.** Both groups count 8 for the whole interval against 4 at the opening. The circuit equations in each group force the full ratio of two. Neither group forces either partial ratio. The same counts and conclusions hold on all six [transfer runs](FLIGHT_PLAN.md). Only the first two windows enter the work calculation.

The first priced leg starts at F entry 47. The last reaches 62832 at its entry 54. Its return reaches F at 56, before both closing marks. Let k be the minimum time per unit of purchased work length on each priced leg. Assume a common time assignment respecting the delivery chain and the measured intervals. The five lengths sum to more than 4.084 in each window, with the original lower bounds giving **k/T < 0.48965**. This inference needs no subdivision of the envelope and no equality between successive receipt intervals.

## 2b · What changes the ceiling?

Date payments at issue. A passage includes the incoming trip and the handling up to an immediate issue. The [reader](price.py) uses the 15 central books from the earlier 19, omitting the four around the launch. The five squared lengths in order are

| Window | F to R | R to 62739 | 62739 to 62748 | R to F | F to 62832 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 55 | 193/288 | 192/288 | 192/288 | 193/288 | 192/288 |
| 59 | 193/288 | 192/288 | 191/288 | 193/288 | 192/288 |

Give all passages starting with a payment from F to R a common duration x. Give all those starting with R to F a common duration y. These two equalities across contexts include other traffic and different next exits. The two directions may differ from one another. Keep the full ordered intake and immediate issue dependence everywhere else.

The reader checks the actual eight links from issue 8 to issue 10 on F to R. It expresses the opening from issue 1 to 2 on that contact in the same variables. Subtracting $2(x+y)$ from this opening gives a row in the span of the recorded circuit equations. Hence

$$T=2(x+y),\qquad x,y\geq k\sqrt{193/288},\qquad k/T\leq\sqrt{18/193}.$$

This ceiling is sharp **for the passage equations and five lower bounds**. Constant unit passage times satisfy every circuit. They give T = 4, and the two longest legs attain the ceiling. With strictly positive separate handling time one can approach it from below.

Drop either direction's extra condition. Call the two priced passage variables x and y again. Consider perturbations preserving every circuit, T and the difference x−y. In each case the row selecting x lies outside the span of these constraints. Thus a perturbation exists increasing both x and y equally. Start at unit durations and take a sufficiently small step. Positivity persists and the other three priced passages have strict slack. The conversion can increase above the proposed ceiling. The same test holds on 57 books, joining the two groups with the earlier panel and omitting prepared station 64158.

### Comparing the guide

[One proposed conversion](CONVERSION.md) passes the earlier half-period comparisons on every train, while the exact optical slope exceeds its ceiling.

The [48-leg guide](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/README.md) takes more than 23 guide periods G for a length below 39.045. If all of that time is travel at the same conversion k, the stronger ceiling requires **T/G > 1.928**. At equal units over 11.075 guide periods need a different explanation. The two instruments have no measured conversion between them. The calculation does not establish a universal speed, proper time or rest energy.

Run `python -IBS flight.py`, `python -IBS price.py` and `python -IBS price.py --extended`. With native dependencies run `python -IB acquire.py --flight`. The archive SHA-256 is `821cfd1fddd72f6bf472c297f7a40c8da6f7ae74c81960a255b284075e40da86`.
