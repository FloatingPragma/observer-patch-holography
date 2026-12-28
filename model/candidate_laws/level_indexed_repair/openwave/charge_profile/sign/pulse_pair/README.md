# Two measured pairs predict the sign of a third [OW-14] [OW-20]

On its fourteenth local credit, observer 160 had received two drive pulses, seven receipts apart. From two **other** pairs and the three isolated pulses, observer 1601 could forecast that this held pair would fail a quarter-power test. Its first new receipt came from **1606**, its second from **160**, the agreed “at most one quarter” answer. On a separate fork with every science payment identical, a reporter that adds isolated powers returned the opposite order. The prediction used neither a fitted phase nor a frequency taken from the simulator. The pickup that generated the reports has a supplied phase and drive coupling. [Plan](PLAN.md) · [Bilateral books](books.json.gz) · [Readings](readings.json) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=reference-sign)

## What the observers measured

The selectable slots are credits **1, 7 and 14** at 160. Call their pulses R, E and T. At an open slot 417 pays 160. At a closed slot, and at every other credit, 167 pays 160. On the main preparation, each selected payer completes one ordinary three-door turn. All seven shutters start from the same quiet opening, with nine external units admitted at 417 and 42 at 167. Each arm uses 42 paid science transfers. Observer 160 receives exactly fourteen and does not issue during the drive. On separate copies its recoverable work is always thirteen payments, checked at all three outlets, followed by a refill test. The work count alone cannot predict the power. [Acquisition](acquire.py) · [Earlier work calibration](../../../../experiments/particle_identification/photon/resonance/second/README.md)

The pickup starts at zero. Each receipt advances the same four-dwell mode; a receipt from 417 adds one equal amplitude. For each registered threshold, a fresh fork of this cut funds a three-door turn of 160 and one of 1606. Observer 1601 has no science entries and receives exactly one ticket from each payer at its own credits 1 and 2. The programmer chooses the order using the calibrated power comparator. All thresholds and shutters share the same gain. The blank is also read at one millionth of the single-impulse power. [Installed pickup and comparator](../../../../experiments/particle_identification/photon/resonance/acquire.py) · [Book-only reader](read.py)

| Preparation at target credit 14 | Power bracket, one isolated impulse as standard |
| --- | ---: |
| All slots closed | [0, 0.000001] |
| R, E or T alone | (0.99, 1.01] each |
| R and E, six credits apart | [0, 0.06] |
| R and T, thirteen credits apart | (3.99, ∞) |
| **Held E and T, seven credits apart** | **(0.06, 0.25]** |
| Same held tickets, sum isolated powers after erasing phase | >0.25 |

The earlier study used a free flight as R and read the two pairs immediately after the second drive, at credits 7 and 14. Here every arm ends at credit 14. The new same-clock comparators reproduce the bounds needed by the forecast. As a separate replacement test, let the original **16-payment free flight from 1940** supply R or let a **single native transfer from 417** supply it. Run R alone and both reference pairs under each preparation. The entire 160 science book and all power-report words agree with the primary arms. Science totals differ: 42 payments with the mounted first turn, 55 with the free flight and 40 with the last-link replacement. The work closing turn at 320 has a different cyclic order after the free flight. The target payouts, closing contact counts and refill agree. Local pulse equivalence on this pickup leaves the incoming flight histories distinguishable.

## What follows before and after opening the held shutter

For a common additive response in a positive inner-product space let $r,e,t$ denote the three contributions at the terminal credit. The R+E result bounds $\|r+e\|$. The bright R+T and the single readings bound $\|t-r\|^2=2\|r\|^2+2\|t\|^2-\|r+t\|^2<0.05$. Since $e+t=(r+e)+(t-r)$, the held power is strictly less than $(\sqrt{0.06}+\sqrt{0.05})^2<0.22$. The physical reporter tests the preregistered threshold **0.25**. [Finite bound and sign theorem](../Sign.lean)

The same held threshold survives an unknown **common coherent blank** with norm at most 0.001. Let $R=b+r$ and $T=b+t$ be the actual single responses. The measured bright-pair vector is $R+T-b$, so $\|R+T\|>\sqrt{3.99}-0.001>1.996$. The parallelogram identity bounds $\|T-R\|^2<4.04-1.996^2$. Adding its square root to $\sqrt{0.06}$ still gives amplitude below one half. No subtraction of a blank power is needed in this prediction. The independent reader verifies these inequalities with rational bounds.

After the held report, subtract the two measured single powers from the held power and add the blank power. Under the same additive response, this equals $2\operatorname{Re}\langle e,t\rangle$ for any common blank. The recorded thresholds give **−0.98 < Re⟨e,t⟩ < −0.8649995**, independently of the reference pair fit. Thus the measurement resolves negative interference for these two pulses on this installed detector. On the [three-source counter](../README.md), two apparently dark reference pairs failed their held prediction. Identifying a signed electric amplitude on a tagged particle still requires an independent physical electric standard and the same elastic channel across shutters. Neither experiment assigns charge or electric attraction to a paid pulse.

Run `python3 -IBS read.py` to check the records. The reader matches every ticket, tests the earlier bounds, derives the held prediction before decoding the held reports, and uses no phase tables or quadratures. Run `python3 -IB acquire.py` with NumPy, SciPy and a C compiler to repeat the 13 exposures and 79 funded reports on each of the two Level 202 collars (radii 15 and 16).
