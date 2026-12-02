# A clocked charge receipt and a clocked source report

We tested the complete histories of all 80 Level 1 receivers. Observer 27 saw the switched weak measurement from source 25. Observer 72 saw a change to source 25's initial load in a separate preparation. When that mark arrived, observer 72's additional reference hand read **10.9665 pulse units** relative to launch, against 11 programmed local pulses. The largest elapsed-time reconstruction error across the 80 receivers was 0.03385 pulse units. [Records, shell counts and numerical controls](results.json)

## What was switched?

Source 25's formed active weak half was prepared neutral or charged on a parked port word. Receiver 27 compared words 17 and 18. Their corrected weak-Z bits select code charges 0 and −1 respectively. Original partner 66 kept the same held bit. The charge switch changed no journal at any receiver. For the sharp-message control we exchanged the vacancy and double at 66 and 25. The native primary book, bookings and versioned repairs ran again. The source-25 report changed from double to vacancy and arrived at all 80 receivers in the same local versions. [Source switch, sham and positive control](../charge/README.md) · [Registered array hashes](../charge/results.json)

| Clocked listener input | Receivers with resolved onset | First tap |
|---|---:|---|
| Newly copied charge outcome of 25 | 1 of 80 | Receiver 27 at the terminal/pre-journal tap |
| Retained copy of that charge outcome | 1 of 80 | Receiver 27 at the same tap |
| Newly arrived sharp mark originating at 25 | 80 of 80 | Each receiver's enrolled distance from 25, zero through eleven |
| Retained copy of that mark | 80 of 80 | Same first arrival, with an extra sensor pulse on each later consultation |

## How was the repeated readout timed?

The measurement extension uses two independent joined-cell port-zero hands. We zero them at the terminal/pre-journal tap. A bare reference gets one π/6 exposure pulse at each productive local commit and the seal. The sensor gets the same pulses and an additional pulse gated by the specified observed input. In the one-acquisition setting a lower weak outcome or marked source origin gates a pulse once. In the retained setting the same stored fact gates another pulse at every later tap. Neither hand feeds back into native repairs. All taps use the individual receiver's order.

At each arm, quadrature and tap we sampled 131,072 fresh, identically prepared meter replicas with independent readout draws. Every receiver was tested from version zero through seal, yielding 1,058 receiver-tap combinations. We propagated the two launched quadratures with the full 12-port exchange operation and read their port-zero projections. One programmed pulse advances the reference by 0.723596 radians. We unwrapped the **observed** sine and cosine click rates to infer elapsed phase. Adjacent reference advances are below half a turn. The simultaneous 99% Hoeffding halfwidth across all 19,044 rates was 0.007603, conditional on these preparations. Maximum observed error was 0.004694. A first signal required one quadrature difference exceeding twice that halfwidth. The smallest first-response contrast for the one-acquisition sharp-mark meter was 0.07361. [Executed experiment](clocked_receivers.py) · [Clock hypotheses and native appointments](../../CLOCKS.md)

At 27, a lasting clocked signal followed a single charge receipt. When the retained record gated a new pulse at every tap, the sensor ran at twice the reference rate. This demonstrates how an apparent oscillation could enter an effective reconstruction through a repeated consultation of one fact. The native v3 releases have zero material-hand samples paired to journal commits. The repeated pulses, replicas and exposure units in this experiment are additions to the measurement contract. Detecting an evolving charged medium requires a receptor that makes new field-sensitive material comparisons at later appointments.

## Did the surrounding material respond independently?

We excluded 25 and 66 on both sides of each primary comparison. Both remaining endpoints had to agree on both before-contact loads and the repair decision. There were **200 endpoint perspectives on 100 enrolled contacts**. The terminal charge switch changes zero of those earlier comparisons. The conserved sharp swap changes **eight perspectives on four contacts**, up to two enrolled hops from the nearer prepared site. At its first accepted contact observer 31 measured its own single and a vacancy from observer 28 in one preparation, and two singles in the other. These independent readings genuinely detect changed surrounding material. The charge switch occurs after the primary appointments, so their null cannot test subsequent charge relaxation.

The later journals contain 6,240 reports of other initial origins, spread over 975 receiver versions including home preparations. All of these reports are identical in the two sharp arms. Removing the prepared origins erases the journal signal even though independent primary contacts changed. The two charge arms also yield identical journals. Timing a traveling source tag and measuring an electrical response in surrounding material require different comparisons. [Eight contact witnesses and clocked timelines](results.json)

## Replay

From the RER checkout, supply the small-sphere archive and the adjacent charge experiment's Level 1 witness. The program verifies input hashes, the source/receiver copies and complete descending-schedule journals in all three arms before it regenerates the meter readouts.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.v3.thermal_probes.clock.clocked_receivers --verify
~~~
