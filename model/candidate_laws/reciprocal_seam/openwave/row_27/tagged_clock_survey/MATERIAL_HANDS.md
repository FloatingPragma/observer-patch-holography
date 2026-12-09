# Two material clocks time a signal with a two-channel receiver

On the tagged 52–40 Level 202 source, observer 53 sends three marked pulses and observer 203 records their arrivals. Each reads a material clock that keeps its calibrated exchange gap for every incident electric flux. Two signed taps at 203 distinguish independently launched signals from two sides of its receiving junction. Both matched-boundary source preparations give the same tagged responses on the same booking. In controls a faster receiver clock and a delayed middle transmission give the same first frequency ratio. The third arrival separates them. [Local counts, aperture and signed fluxes](material-hands.json) · [Replay](material_hands.py)

## The two observers' clocks

Use release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive identifies the enrolled seams and initial material. Observers 53 and 61 hold a vacancy and a neutral weak single, both with charge zero. Observers 203 and 202 hold a charged weak single and a double, both with charge −3 in thirds of the electric unit. The two enclosed material contacts are disjoint from each other and the six-owner source. Use the previously weighed arms, sharp stock read and parked exchanges of the source on fresh copies. For the single-holder pair the five-contact energy contrast before and after the sharp read is 0.388584 and 0.105176 contact units respectively. The field pulse probes the preparation after that read. [Source and readout disturbance](MATCHED_PILOT.md)

On either hand let the two words be the two orientations of its stocks. A complete exchange interchanges the words, has unit amplitude, and deposits zero electric current, since the charges at the two ends are equal. The load-contrast energy of the isolated contact agrees in both orientations. So does its electric energy $F^2/18$ for every signed field $F$. Its traceless Hamiltonian in contact-action units is always $-X/2$, where $X$ interchanges the words. This remains true at 203–202 while the optical field on that seam changes. The registered face update uses only electric and magnetic values. It cannot distinguish the two clock orientations. Park all other **material** contacts, apart from the specified transmitter swaps. A clock initialized in one orientation then gives a changed-load probability $p=\sin^2(\theta/2)$ after local accumulated action $\theta$. In the commissioned window $0<\theta<\pi$ the hand reads $2\arcsin\sqrt p$. Repeated load counts give a phase interval. A station's absolute phase can have its own origin.

Observer 53 makes the signal by a full exchange on 53–42, one free field update and the inverse material exchange. Its two possible clock stocks give the identical signed launch of −3 and return of +3, since each has charge zero and 42 carries a charged weak single. Its material hand is parked for that one update, with the clock word temporarily carried on 42 and restored to 53 with the same amplitude. The field pulse produced between the two swaps is measurable. This supplies a temporally identified, reversible emission by the owner whose clock timestamps it.

## An angular discrimination control

The earlier three-face aperture has exactly one active face at observer 203. Its two chosen signed taps 203–200 and 203–201 have rank one. One additional fully enrolled hexagon, 203–202–205–207–206–201, supplies the second independent face at the receiver. The remaining third edge at 203 is also its clock contact. Adding this one face is minimal among face additions for these taps. The replay verifies both signed endpoints, enrollment and core membership on all six new edges. Face activation and hand dwells are commissioned on archived wiring.

Two independent reference pulses on 248–251 and 205–207 yield first signed pairs $(1/9,0)$ and $(0,-1/9)$ in charge-thirds. The response to 53 first appears as $(1/243,0)$ and next as $(4/243,-1/2187)$. For each of the 30 sharp source outcomes, the complete two-component response to each launch equals its paired tagged-minus-blank response on every other outcome. This follows also from linearity of the field updates and the identical prescribed launch; the replay propagates every word and both taps explicitly. The calibration detects a switch in which of the two junction channels the pulse reaches. An independently common, invertible linear map of a local ray direction into these channels would also preserve whether two nonzero outputs are collinear, even before fixing an angular unit. At present these components are face currents. Identifying them as momentum or null-ray bearings in a common proper frame still needs an independent physical mapping.

## What the three marks distinguish

In all copies book emissions at operations 1, 5 and 9. At each operation advance the receiving hand by $9/50$ exchange radians and the sending hand by $6/25$ when it is active. Their initial phases differ. An acquisition retains all emissions. Its paired control omits exactly the selected tag with the same local timing. Per sharp source word the receiver takes the first signed difference at its two taps. Native flux readings in this construction are exact. The first signal at every arrival is $1/243$ in charge-thirds. A physical flux meter with absolute uncertainty on each arm below $1/972$ could separate that signal from zero at threshold $1/486$. On separate copies the observers read their local load counts at the emission and reception events. The operation numbers specify a reproducible ordering of the apparatus. The elapsed quantities compared below are the two differences of the observers' own measured material phases.

The measured frequency transfer of a pair is the emitted phase interval divided by the received phase interval. In either source arm the two normal spacings are $18/25$ on each native clock and both ratios are one. This is a positive test of an electrically insensitive material hand with a receiver that distinguishes a source background on the related aperture. It is also a null test for a common physical redshift assigned to these particular readings. The ratios use the locally booked actions; an independent rescaling of receiver dwell changes its clock reading.

| Preparation or control | First received/emitted frequency ratio | Second ratio |
| --- | --- | --- |
| Higher-energy source, original hand bookings | [0.98518, 1.01454] | [0.98739, 1.01284] |
| Reference source, original hand bookings | [0.98747, 1.01688] | [0.98524, 1.01066] |
| Increase receiver action by one quarter throughout | [0.78868, 0.81000] | [0.78647, 0.81489] |
| Hold the field for one operation during propagation of the middle tag | [0.79003, 0.81163] | [1.31510, 1.35545] |

Each bank has $2^{22}$ independent simulated copies. Hoeffding intervals with a joint 99% coverage allowance across the 24 banks propagate through the monotone phase decoder. The fast hand predicts $4/5$ for both intervals. Holding the field after the second launch adds one local wait to the second reception, leaving the third arrival unchanged. It predicts $4/5$ and $4/3$. Two marks alone cannot discriminate these two controls by their frequency ratio; three suffice. An arbitrary delay affine in the emission sequence can still mimic a constant frequency shift. Distinguishing that wider class requires independent path or clock calibration.

## What remains for OW-27

The two hand Hamiltonians and their insensitivity to the passed electric current are structural consequences on the registered isolated contacts. The clock experiment and the two-channel positive control close a contact-action and detector calibration on this aperture. They yield no source-dependent time dilation or optical deflection. The missing identification is a sourced geometry that determines proper clock intervals and the propagation of an independently identified light signal on the same opening. A finite implication connecting the weighed source to those recorded differences would suffice below direct sensitivity. [Native source, propagation controls and conditional metric prediction](ONE_PULSE.md)

Run from the RER repository root:

~~~
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.tagged_clock_survey.material_hands
~~~

The optional `--archive ROOT` reacquires the source neighborhood, both clock contacts, and the extended optical aperture from the original run.
