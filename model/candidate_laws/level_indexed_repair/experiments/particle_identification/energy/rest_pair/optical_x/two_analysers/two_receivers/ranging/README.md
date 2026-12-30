# X predicts when either neighbour’s echo will return

**A four-tick hold at L or R added four ticks to X’s return reading. The other neighbour’s return kept its prompt date.** This held on both optical preparations and under all three tested ways of ordering X’s incoming receipts. Training on one- and two-tick holds predicted all 12 four-tick tests. Changing X’s receipt order moved the reported prompt time by one tick on the same direct contacts. [Plan](PLAN.md) · [Raw local books](books.json.gz)

### Three paid clocks on the actual optical catch (2a, 2b)

Use source 1, blank optical plates and the original 5,167- or 5,169-contact flight. On an unmodified copy of each captured X, the original six-stage job at W and its restoration reproduce the [optical work record](../../../README.md). The echo apparatus is then commissioned on a different copy. R already faces X. L pays two jobs through its other doors, whose deposits are withdrawn, bringing its next door around to X. Without commissioning, L’s first answer goes to its junction and R’s answer reaches X.

X (32676889) counts receipts from its middle neighbour A (32676894). L (32676876) and R (32676866) each count payments from a different outer junction (32670739 and 32676871 respectively). Each motor receives funds for 12 full three-door turns; the initially vacant right motor also needs a resident. All three outputs are retired after each turn. The reported times use only payments received by the named observer.

At X’s first tick, admit three science grants. X pays L, A and R through three separate doors. Retire that middle science deposit at A. L and R can reply once each. Where a wait is requested, park the new science deposit and release it at the enrolled reading of the reflector’s own clock. Both the incoming inquiry and its outgoing reply remain in that observer’s book. Retire the echoes at X so its prompt return cannot fund a further circulation while the other neighbour waits. With all motors running and the launch withheld, X receives eight clock ticks and neither reflector answers.

### Held prediction and the range question

| X’s receipt order | Prompt return | One-tick hold | Two-tick hold | Predicted four-tick hold | Measured |
| --- | ---: | ---: | ---: | ---: | ---: |
| Native or clock last | 0 | 1 | 2 | 4 | 4 |
| Clock first | 1 | 2 | 3 | 5 | 5 |

Entries are X’s own motor receipts between its outgoing science issue to the chosen neighbour and its direct return. The held neighbour independently recorded four ticks from inquiry to reply; the opposite reflector recorded zero. A zero at X means both science events fall between the same two clock receipts. The native order and the clock-last control coincide on the measured slots.

The caller, the physical contact and the two science payments per direct round trip are unchanged across the tested waits. Moving the hold from L to R exchanges which return is later. Moving a clock ticket within X’s intake shifts the absolute reading while preserving the held increment. The records therefore separate a known change of turnaround from a difference of endpoints. They supply a local calibration for the delay and leave the physical transit time, speed, endpoint distance and the frequency of a released excitation open.

Run `python3 -IBS read.py` to verify every science ticket, motor issue, retirement, gate cut, prediction and work comparison. Run `python3 -IB acquire.py` with NumPy to repeat the 46 exposures on the two bounded Level 202 collars.

The [outer-reflector experiment](extension/README.md) compares that calibrated wait to the extra return time when a prompt signal actually travels one contact farther.
