# Row 29 controls and falsifiers (gate G3)

**Local grade Partial. Filing verdict HOLD.** All controls below are retrospective: they were run with the results known. Each claim lists the record that would falsify it and the control in the receipts with its outcome.

| Claim | Record that would falsify it | Executed control and outcome |
| --- | --- | --- |
| A released pulse is source-free and obeys the curl recurrence on the declared chart | A loop-minus-parked difference that breaks DE = 0 or the recurrence; a matter record that changes after release | Reversed loop flips every difference; curl off gives 0 at both remote seams; matter unchanged after release on both charts ([finite pulse](data/finite-pulse.json)) |
| Neutral bookings predict the held magnetic readings | One held reading on either opening that differs from the prediction | 0 disagreements at all six corner conventions on both openings, 1,128 and 2,376 readings. Without the missing-return term every corner convention mispredicts on the archived opening, 14 to 178 readings per wait ([wave clock](data/wave-clock.json)) |
| The screen wave is transverse | A longitudinal fraction above R²/(24 − R²) | Largest 0.00123 percent over 74 momenta; recomputed by `headline.py` from the seven measured impulse responses ([screen field](data/screen-field.json)) |
| Three seams recover the free field | Two preparations with equal records | 207 of 207 distinct at threshold 1/9 in 70 and in 140 updates; at threshold 1 only 148 of 207 in 140 updates; the tested one- and two-seam arrays each leave at least one of the modes with eigenvalues 6, 7 and 8 unseen ([identification](data/pulse-identification.json), [observability](data/wave-observability.json)) |
| First-arrival delays are no Euclidean ruler | A tripod whose six delays fit a Euclidean configuration | 46 of 46 incompatible at every floor ([ranging](data/wave-ranging.json)) |
| The wave speed is the limiting speed | A faster channel on the same calendar | Occurs: tags at 3/4 and 9/16 against 1/2. Alternate appointments give 3/16 and 9/64. The order follows the calendar ([wave clock](data/wave-clock.json)) |

## (a) Changed law on the row's own object

The receipts hold one changed law on the field: the face update held off (curl off). It lets nothing move, so by [section 6](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#6-the-form-of-every-test) it is excluded as a control of a property that vanishes with the motion. Not run: a changed face law that keeps the chart and the seam rule and moves the field, for example a different face weight or a different step, read by the same receivers. In the signal race the walk chart at h = 1/3 is unstable (curl eigenvalue 63.51 against the bound 36) and the simple-face chart misses the range fit by 25 percent. These are other declared charts, not changed laws on the same chart.

## (b) Planted effects the instrument detects

- Signal race: a planted anisotropy (4,070 seams read at weight 0.8 within 36 rings of A) reads a second harmonic of 4.4 percent against 0.7 from random bearings. Shuffled reflector labels raise the mean misfit of the pulse to 37.6 percent ([race](../../model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/README.md#result)).
- Identification: contrast errors of 1/1000, 1/100 and 1/20 and up to eight substituted reports; the decoder with error intervals identifies the source in each case, and at 1/100 the nearest exact record can select the wrong circuit.
- Material reader: an unread orthogonal copy of the colour reference lowers the interference probability from 1 to 1/2, which shows that the material and reference control is sensitive to coherence ([polarization channels](data/polarization-channels.json)).

## (c) Gates that are identities

- On each complete neighbourhood of a three-gateway wiring the two-contact bookings return in 3 of 9 words and reach six translated owners once each, and the six-seam face curl has 6 on the diagonal and −1 for each of six neighbours. Both are fixed by the wiring that both instruments read: K = 9(I − P) in the interior. The research replay checks the entry-wise identity K = 9(I − P) − D before the held test (`finite_range_transfer` in [wave_clock.py](../../model/candidate_laws/reciprocal_seam/openwave/row_29/wave_clock.py)), and the held readings then follow from the native field step at h = 1/3. The 3,504 agreement tests that the neutral bookings and the declared field update read the same finite graph, boundary included. It earns no credit for the emergence of a wave.
- The curl-off control returns zero by construction.
- In the race, M2 = 2 M1 = 2 J by declaration, and the two-way protocol does not depend on the zeros of the hands; both are identities of the protocol.
- The cosines 7/9 and 5/9 of the regular modes follow from cos ω = 1 − h²λ/2 with λ = 4 and 8.

## (d) Intervals, selection and power

No statistical statement is made. The field readings are exact rational computations on simulated preparations, not sampled draws. The contrast-error bounds of the identification are worst-case intervals, not confidence intervals. The race harmonics are compared with the 95th percentile of 2,000 random-bearing draws; those draws test the reader, not the law. Selections: the camera faces are all 188 enrolled six-seam faces; the receivers 19, 30 and 86 and the face 20 receiver are named in the research code; the race stations come from the collider's ruler reader with draw 0. One seed, one draw and one station set are used in the race.
