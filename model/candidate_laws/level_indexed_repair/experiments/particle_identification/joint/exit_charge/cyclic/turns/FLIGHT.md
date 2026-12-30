# Can an incoming payment perform the turn?

**Only on four of ten combinations of entrance and starting reading.** On the other six a single optical input produces a response outside the five that carry the sixty rotations. In two cases both pairs agree on a wrong identification. The same four observers, paired differently, distinguish all ten responses with one more survey. Their answer predicts which outside stations get the next two payments.

These are paid instruments on level-indexed repair v0.1. The final law remains open. [First test](FLIGHT_PLAN.md) · [Test across openings](ALL_PLAN.md) · [Native releases](flight.py)

## 2a · What the arrivals pay for

Use the [optical input](../../../../energy/rest_pair/optical_x/mobile_meter/README.md) from 1940. It reaches X, station 32676889, after 5,167 or 5,169 payments according to the circulation. Compare the archived route digest and final contacts. Both guides are commissioned. X receives a grant to make its first payment and keeps no stock after the laboratory withdraws its resident. On a control with the original catch removed the grant alone buys no payment.

The second payer, 32676876, directs the release towards W or Y. It takes six payments from X to reach W (32670721) and fifteen to reach Y (33360896). The ordinary service runs along the chosen guide. At the ring the surplus can travel until it reaches an exterior catcher. The laboratory parks that exit. Workers and observers have the following address labels in this rotated mounting.

| Index | Worker | Catcher | Pilot for the survey |
| --- | ---: | ---: | ---: |
| 0 | 32674305 | 32674310 | 32674307 |
| 1 | 32676864 | 32676871 | 32676868 |
| 2 | W | 32670726 | 32670723 |
| 3 | 33358336 | 33358343 | |
| 4 | 33363969 | 33363974 | |
| 5 | Y | 33360903 | 33360900 |

Run the [ordinary survey](README.md) before release. At reading 1 an A question costs one admission at W and B costs one at Y. Both preparations of reading 1, using A or B from 0, give the same result. W gives **2** and Y gives **3**. Each unit reaches its own outside catcher again on the very next payment. Both pairs read the result in a fresh survey with the route and the arrival hidden.

**Who supplied that payment?** Intercept it one transfer before it enters the ring. Without replacement the late reading remains 1. A fresh grant directly at the same inlet reproduces the complete late survey. A grant at the opposite inlet switches the answer. The incoming ticket at W or Y distinguishes passage from replacement. The 80 trials include both circulations on bounded Level 202 collars 5 and 6. [Books](flights.json.gz) · [Independent replay](flight_read.py)

## 2b · Two false agreements

Repeat across the five openings. Give the laboratory only the arriving unit, even if its stopping rule calls for more. The [calibrated single questions](selection.py) give the table below. The subsequent two surveys each restore the ring before the next question. The last column gives the actual exits for further questions at 3 and then 5.

| Opening | Via | Full turn | Single payment | First pair of panels | Subsequent exits |
| --- | --- | ---: | ---: | --- | --- |
| 0 | W | 1 | 5 | Outside menu | 3, 5 |
| 0 | Y | 1 | 6 | Both report 0 | 3, 4 |
| 1 | W | 2 | 2 | Both report 2 | 5, 3 |
| 1 | Y | 3 | 3 | Both report 3 | 2, 5 |
| 2 | W | 4 | 7 | Both report 3 | 3, 2 |
| 2 | Y | 0 | 0 | Both report 0 | 3, 5 |
| 3 | W | 0 | 0 | Both report 0 | 3, 5 |
| 3 | Y | 4 | 8 | Outside menu | 5, 4 |
| 4 | W | 3 | 8 | Outside menu | 5, 4 |
| 4 | Y | 2 | 9 | Outside menu | 4, 0 |

For example, after Y enters on 0, both pairs again read 0. If that identification were correct, the later grant at 5 would reach catcher 5. It reaches **catcher 4**. Likewise reading 7 first looks exactly like 3. Here **catcher 3** receives the payment that 3 would have sent to catcher 2.

Repeat the survey beginning at 1 and ending at 0. Compare 0 with 2 and separately 1 with 5. Each pair uses just its own two sets of marked intervals. Both resolve the ten [registered signatures](ALL_PLAN.md). Keeping the original first pair would leave a tie between 0 and 8 across all 720 orders of the six questions. The two later exits agree with both forecasts on all 120 trials including interceptions and replacements. The equality is exact for these preparations with intact receipts. An ordinary grant again gives the same late payments. [Continuing books](single.json.gz) · [Two independent forecasts](single.py)

One W entry on 4 and one Y entry on 3 even leave the same recurrent opening (8). No later sequence of first-exit probes on this isolated ring can tell which happened. The approach tickets can. The finite action belongs to the apparatus with its stopping rule. To identify a transported gauge current, an independent drive on the travelling excitation would need a response that these substitutions cannot reproduce.

Run `python3 -IBS selection.py`, `python3 -IBS flight_read.py` and `python3 -IBS single.py` for the checks. Run `python3 -IB flight.py` with NumPy and a C11 compiler to repeat both collections.
