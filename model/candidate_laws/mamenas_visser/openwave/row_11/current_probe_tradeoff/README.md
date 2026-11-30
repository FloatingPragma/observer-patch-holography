# The phase-reference probe distinguishes daughters on the two-mark branch

Both simulated stations at USB levels 12 and 13 independently calibrate a phase-reference comparison and use it after the same far material transfer and face sign word. It distinguishes three charged orbital labels on the two-mark outputs. Among outcomes that actually transfer a mark to the probe, neither comparison sign distinguishes the labels. This separates an independent orbital response on the delivered matter from a signed material-current response on the same instrument. All three target masses remained held out. [Design](DESIGN.md) · [Joint count records](records.json.gz) · [Finite readout implications](ProbeTradeoff.lean)

The stations reuse the 240 held USB donor excerpts, independently herald the axial source parent and run both calibrated neutral inputs. They read the three contact signs and the terminal site, three calibrated impulse probes and circular daughter on each face event. For the two-minus then plus word with the same far mark and its matching rotor shifts, the detector records the daughter and sends that actual single-mark output to the spare seam from port 0 to port 7. The secondary contact retains its comparison sign and reads both final sector bits. All refusals at the parent, neutral and face stages remain in their banks. [Held source and initial signed impulse calibration](../terminal_impulse_daughter/README.md)

The independent probe axis uses equal Cartesian components in directions 0 and 1 and a controlled quarter turn. Auxiliary standards with known Cartesian and relative-phase preparations calibrate the native sign response before the daughter run. Separate reference copies calibrate the marked fraction. The experiment also uses a real reference, opposite quarter turn, sharp clear and sharp marked references, and coherent and incoherent half-mark preparations. [Executable probe and independent composition check](measure.py)

| Shared probe records after the matched face transfer | Simultaneous 99% bound across stations, levels and neutral inputs |
| --- | --- |
| Adjacent daughter gaps in negative-sign rates conditional on two marks, half-mark quarter-turn references | Above 5.40 percentage points |
| Largest difference among daughter labels in either signed collection rate | Below 0.234 percentage points |
| Conjugate daughters with real reference, negative sign conditional on two marks | Gap below 0.301 percentage points |
| Coherent and incoherent half-mark preparations, complete sign/sector bins | Differences below 0.261 percentage points |

The opposite quarter turn reverses the negative-sign ordering. Across settings that allow current, the records include **975,803,915 simulated collections**. The recorded nonzero charge current is a one-mark increase at the auxiliary port paired with a one-mark decrease at the existing daughter port. The two-mark outputs leave each port's occupancy unchanged. The count banks use multinomial draws from the checked finite outcome laws. Exact binomial marginal intervals cover the calibration and the compared records.

## What follows for this native contact

Write $w$ for the measured marked fraction of the independent auxiliary probe. When the auxiliary sector is clear, their two orders are orthogonal. The retained sign projection gives each order probability $1/4$ for each sign. The native sign-conditioned turns preserve sectors, so each signed collection rate is $(1-w)/4$ for every charged daughter. On the marked-reference branch both registers remain marked. The negative comparison frequency conditional on that output is $(1-|\langle b,d\rangle|^2)/2$, where $b$ is the independently calibrated reference and $d$ is the already recorded daughter. Orienting the reference changes that frequency. Preparing a coherent rather than an incoherent auxiliary reference cannot mix the two branches in these records. Their different total mark counts make them orthogonal after the sector read. [Existing sharp transfer identity](../../row_24/current_coincidence/README.md) · [Exact readout implications](ProbeTradeoff.lean)

Let $T$ be the measured probability of collecting a mark and let $\Delta$ be the conditional difference in a sign frequency on the two-mark outputs. Then the same difference in the full joint frequency is $(1-2T)\Delta$. The replay checks all outcomes against this split and predicts each collection rate from the independently calibrated marked fraction. It also checks the direct product-space operation on the actual accepted face outputs. This coupling reads the orbital labels in its zero-net-transfer branch. The remaining premise for species identification is a current coupling that distinguishes independently identified charged daughters in a transferring outcome. [Complete probe instruments and replay](measure.py)

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.current_probe_tradeoff.measure
~~~
