# What can two sellers predict in three ticks of the ring clock?

**On 33 held returns, observers 33363969 and 33360896 predicted the work readings of the other four ring stations. Every return took three ticks on the same independently funded clock.** Five different spatial patterns appeared in that interval. A complete circuit and a turnaround gave different readings at the same price in ticks. This measures a spatial and a temporal response on the same releases. [Selection and timing forecast](PLAN.md) · [Independent reader](read.py) · [Viewer replay](replay.json)

## Time a return, then measure work around the ring

Use the [far-catcher ring](../../../README.md) on the bounded Level 202 chart and its matching complete Level 1 mounting. One surplus leaves ring station 0 (physical 32670721); the working doors are free to advance. Its exterior neighbour funds the [independent clock](../README.md). Each full motor turn sends one payment to 0 and two to other payees. The laboratory retires all three clock deposits before the next ordinary service. This active separation and the six-site ring order are parts of the instrument. No other station is assigned the motor's time.

From 770 earlier science-only launches, select **every** six-contact excursion back to 0 completed before the scientific unit first enters the motor. There are 60 such windows on 52 launches. The last condition keeps the clock motor off the selected scientific paths. The original two timed examples, flight 85’s second excursion and 161’s first, suggested three clock payments for six contacts. The other 58 intervals had no independent timing measurement. On both levels the motor delivered three actual payments between the two bounding source departures in all 60. Removing the separately identified motor tickets recovers every science ticket up to and including the departure after each selected return. Reversing intake priority on six selected launches preserves the departure dates and all measured prices. The powered blank runs through 20 motor turns without a science issue. [Level 202 books](level202.json.gz) · [Level 1 books](level1.json.gz) · [Native acquisition](acquire.py)

**Observer measurements and shared events (2a, 2b).** At the source gate immediately before each bounding departure, take separate copies for the six sellers. Each sells its next three actual jobs, with the other stations waiting. Add one grant after each refusal. Define $w_u$ as the cumulative price for the counterclockwise job minus the price for the clockwise job. Every working payee records its own receipt. The table gives the change in $w_u$ from the beginning of the selected excursion to its end, measured in grants.

| Kind of measured response | 0 | 1 | 2 | 3 | 4 | 5 | Windows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Counterclockwise circuit | 3 | 3 | 3 | 3 | 3 | 3 | 8 |
| Clockwise circuit | −3 | −3 | −3 | −3 | −3 | −3 | 18 |
| Turnaround at the opposite station | 3 | 0 | 0 | −3 | 0 | 0 | 16 |
| Turnaround with work change at 2 | −3 | 0 | 3 | 0 | 0 | 0 | 12 |
| Turnaround with work change at 4 | 3 | 0 | 0 | 0 | −3 | 0 | 6 |

Why can the unclocked tickets also predict these independently purchased readings? On this preparation the payer has one or two residents at the gate. Its three cumulative prices increase by one at each successive door. Each scientific issue raises the rank of the chosen door by two and lowers the other ranks by one. Therefore the change of $w_u$ is three times the number of counterclockwise issues minus three times the clockwise issues. The six signed clocked price changes agree with this forecast on every window. The untouched metrology geometry and the probes on disposable copies matter here.

## Hide four spatial readings

Use the first 385 openings to commission the spatial readout (27 qualifying windows). No single seller distinguishes all five patterns. Starting away from the motor and following the ring order, 2 and 3 are the first adjacent pair that does. Retain their two recorded changes and the six-site comparison learned in commissioning. On the second half of the archive, their two changes identify the other four measured prices in **33 of 33** windows. All five patterns occur in this held set. This is a split of known launch preparations for testing the newly bought readings. Its frequencies of occurrence are specific to the enrolled cycle.

Even a simple pair of spatial filters distinguishes the original timing standards. On flight 85’s second excursion the six prices change by −3 each. Their sum is −18 and their alternating sum is 0. On 161’s first excursion the sum is 0 and the alternating sum is 6. The alternating filter has a period of two registered sites chosen by the observer. Neither the register spacing nor that filter period measures a free particle’s wavelength.

## A single fixed spatial mode fails this measurement

Suppose all six readings come from one common complex amplitude $z$, with a fixed response at each seller across these preparations. For a linear pickup with an arbitrary phase at each seller, the spatial vector is a fixed offset plus two columns multiplying the real and imaginary parts of $z$. For a fixed-reference intensity pickup $|b_u+a_u z|^2$, there is a third column multiplying $|z|^2$. Differences of two dates or two such fixed price channels obey the same bound. Arbitrary amplitude, phase and frequency history of this single mode are allowed. Its spatial vectors have affine dimension at most three.

Subtract the first row in the table from the other four and retain just stations 0 through 3. The resulting integer determinant is **162**; the measured affine dimension is four. This excludes both specified single-mode accounts of the clock-gated seller responses. Several modes, changing spatial couplings, nonlinear pickups and the measured routing memory remain possible. The positive result is the independent tick forecast and the two sellers’ held prediction. OW-30 still needs the same freely evolving matter mode’s phase, an independent spatial scale, a calibrated frequency and their massive dispersion. Repeated returns on one observer’s clock alone supply none of those identifications.

Run `python3 -IBS read.py` for the cold comparison, `python -IB acquire.py` for native reacquisition on both mountings, and `python3 -IBS cards.py` to check the replay.
