# When an exterior observer can first detect the entropy source

Following the four initial contacts, two further comparisons at exterior port 1 suffice to reconstruct all twelve fixed-marginal source variations. A separate waiting-clock ruler and a spin-amplitude ruler yield opposite area responses on the same regional source. [Reconstruction, calibrated rulers and finite proofs](live_ruler/README.md) · [Current row assessment](../../row_27/README.md)

An exterior observer first distinguishes the two four-port entropy preparations at its **second** scheduled contact. A single terminal polarization measurement suffices, even when the observer discards every repair sign and forgets its initial label. A separate intervention confined to port 0 also reaches this detector. This establishes transmission on the same finite preparation that has a bulk entropy derivative of $+0.004113850655$ nats and an equal, opposite derivative in the exterior information. [Entropy construction and theorem](../spatial_stationarity/README.md) · [Probability enclosures](intervals.json)

Two more exterior receivers now read the outgoing material, and signed-spin tomography reconstructs a common intrinsic ruler on all 20 faces. The apparent angular shift of +62.7601 microradians reverses when the receiver polarizers exchange places. The polarization-complete detector has exactly zero angular redistribution. [Two-receiver measurement, ruler and controls](FOCAL_PLANE.md)

## What the observer does

Ports 0, 5, 7 and 1 begin with registered x, y or z polarizations in the first triplet. Before the first contact, transfer probability from xx and yy to xy and yx on ports 5 and 7 when port 0 is z. Compare transfer parameters $t=-1/32$ and $+1/32$. The observer at 1 starts independently uniform. Run (0,5), (0,7), (1,5), (1,7) in order. The SWAP sign triggers the native active setting after a negative outcome. All 16 histories count. The localized sender control uses the uniform source and rotates only port 0 by the native (0,5) active rotation before the first contact. Its blank uses the identity. [Declared design](DESIGN.md) · [Simulation and six-level detection](run.py)

After the first exterior contact, every read on the receiver's local polarization, own first sign and own prepared label has the same law across arms. At fixed label on port 5, the label at port 0 is uniform in every arm. Averaging its three rotated basis polarizations makes the probability of first inner activation exactly $1/3$, including after the localized launch. The transported stock at port 5 depends only on its label and that activation. The later (0,7) booking sums to probability one when its outcome is unobserved. The same mixture therefore reaches the first exterior contact. [Finite mixture identity](CausalReadout.lean) · [Outward-rounded enumeration](certify.py)

After the second contact, the receiver can read its terminal stock against three fixed polarization projectors, or just count its own active bookings. The table gives the difference in probability of a binary reading. The detector for the bare terminal read reports y or z for the entropy transfer and x for the localized launch. It uses the same fixed projectors in both arms of each comparison. The clock detector reports exactly one tick across the two exterior bookings. Its verdict needs neither sign ordering nor any interior record. [All raw counts and decision rules](records.json)

| Exterior read | Entropy transfer | Held 99% interval | Localized launch | Held 99% interval |
| --- | ---: | ---: | ---: | ---: |
| One terminal polarization read | 0.0002480602 | [0.00021713, 0.00027857] | 0.0000886410 | [0.00005544, 0.00011688] |
| Prepared and terminal polarization labels | 0.0006778160 | [0.00065330, 0.00070767] | 0.0001930380 | [0.00015524, 0.00021828] |
| Exactly one local clock tick | 0.0037766623 | [0.00362671, 0.00388564] | 0.0011733652 | [0.00100362, 0.00126259] |

## What the native clock times

Repeat independent four-contact cycles until the observer records a nominated pair of signs. Count local ticks in *all* cycles, including the return cycle. The expected time to tag $j$ is the mean tick count per cycle divided by the tag probability. This follows by conditioning on the first cycle and includes correlations between its cost and success. Each tag also occurs on the blank. The two returns have distinct baseline rates and respond to the same source in opposite directions. [Stopped counts](records.json) · [Checked first-step and common-scale lemmas](CausalReadout.lean)

| Exterior tag in chronological order | Mean ticks at $t=-1/32$ | Mean ticks at $t=+1/32$ | Ratio | Simultaneous 99% interval |
| --- | ---: | ---: | ---: | ---: |
| Negative then positive | 3.01376414 | 3.00753444 | 0.99793292 | [0.99738490, 0.99845710] |
| Negative then negative | 5.92346026 | 5.99361980 | 1.01184435 | [1.01149979, 1.01222400] |

A single source-dependent factor multiplying both reference times is incompatible with these records. The mechanism already measured is a change in the frequencies of the return tags. A propagation delay for an identified launched ray still requires an independently paired emission and arrival and calibrated optical endpoints.

## What the angular instrument measures

Replay the two exterior settings on fresh material pointers in forward and reverse order. Compare the outputs by SWAP. A double activation is necessary to see ordering. On that word the rotation difference has angle 0.72892532 radians for the first triplet and 0.10081665 for the second. Isolated single-contact and zero-generator-line tests predict the mean SWAP outcome on twelve registered icosahedral pointer directions. Conditional double-active predictions are 0.15218715 and 0.00337825. Held six-level comparisons enclose them in [0.15202610, 0.15229090] and [0.00336617, 0.00340902]. The source modulates the frequency of that word. [Six-level forward/reverse comparisons, single-stop and phase calibrations](records.json) · [Independent generator calculation](intervals.json)

The squared overlap of the two measured rotation axes is 0.00405272 in the first triplet and 0.19039172 in the second. Global frame rotations and positive rescaling of a generator preserve this angle. These native material axes therefore give mutually incompatible readings under the proposed identification of both sets with the same pair of spatial directions. The experiment compares internal pointer transport on copies. A spacetime connection would require freely propagated reference directions and a common spatial calibration.

## Connection to the gravity theorem and OW-27

For gravity premise G1, this packet supplies an agreed event order, one native clock, a localized calibrated sender control, two external angular receivers and a common intrinsic ruler on the full finite screen. The causal onset refers to the stated schedule, preparation and receiver. The fixed-setting surface has the same intrinsic area in both entropy preparations. A dynamical proper-area response and the identification of light and clocks with the same spacetime metric remain open. The spherical construction computes bending, gravitational time dilation and Shapiro delay with a supplied optical action. [Gravity premises G1–G6](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L118) · [New common ruler and optical test](FOCAL_PLANE.md) · [OW-27 and the spherical construction](../../../../interval_echo/openwave/submission_preparation/row_27/README.md)

## Reproduction

These six arms are fresh finite preparations under the public Mamenas–Visser implementation. The USB formation manifest lists levels 0, 1, 2, 6, 12 and 13. It supplies a separate archive population with its own preparation and sampling protocol. [Archive identity and reproduction](../REPLAY.md#data)

Run from this directory with the RER Python environment and the workspace Lean toolchain.

```sh
../../../../../../.venv/bin/python -B run.py
../../../../../../.venv/bin/python -B ruler.py
../../../../../../.venv/bin/python -B focal.py
../../../../../../.venv/bin/python -B certify.py
../../../../../../.venv/bin/python -B check_lean.py
```

The first command checks the saved deterministic simulation receipts. Each of six preparation arms includes $2^{17}$ ordinary event-by-event trials and $2^{30}$ independently sampled aggregate cycles. The terminal detector uses a further $2^{34}$ cycles per arm drawn by exact multinomial grouping, and each stopped time uses $2^{29}$ returns drawn from the negative-binomial stopping law. Large totals are simulated aggregate draws. Clopper–Pearson bounds, exact stopping-probability inversion and a conditional Hoeffding bound use an elementary error allocation of $0.01/512$. The ruler and focal commands check the signed-spin tomography and both exterior receivers. The fourth command independently enumerates the golden-coordinate construction with 60-decimal interval arithmetic. The last checks ten finite algebra lemmas in Lean. The entropy and causal measurements are executable-model results.
