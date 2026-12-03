# Can an already-open release stay in a calibrated motion range?

On the 18- and 30-port Level 13 guides, an open-contact phase filter prepares a much narrower energy band before release. It increases the fraction of admitted releases that give an intact low-bin reading. It does not close the untrimmed motion ledger. A separate echo survey of the same circuit stations does not turn local guide readings into a physical ruler. [Detector receipts and survey](narrow-open-release.json)

The [released-pair follow-up](RELEASED_PAIR_ECHO.md) gates two clocked echoes on the tagged pair rather than the fixed survey targets, then tests what the first pulse changes.

These are fresh finite replays on registered Level 13 wiring with the same charged weak-singlet bound pair, colour reference, and supplied mobile side contact as in the [prior recoil experiment](LOW_MOMENTUM_LEDGER.md). The filter, coherent mobile support, and optical clock are controlled instruments. The two circuits share an archive footprint. Neither is a new native full-sphere result.

## Narrow the source before motion

Let $H_o$ include the open side interaction from the first preparation step to the final receiver. Book a reference energy $E_*$ from the separated zero-bin weak-pair line and the $+1$ colour line with support momentum zero. It is an apparatus reference, not a vacuum reading. At exposure $t$ bring together the phase-comparison arms $I$ and $e^{-it(H_o-E_*)}$. The recorded bright outcome applies

$$
F_t(H_o)=\frac{I+e^{-it(H_o-E_*)}}{2}.
$$

Start at $t=1/16$ and double up to either $4$ or $32$ exchange-duration units. Reject dark outcomes before release. The product through $t=2^{m-1}/16$ averages all $2^m$ consecutive phase steps of size $1/16$, since each subset of the dyadic exposures gives a distinct binary sum. The generator is then held unchanged while the prepared cohort propagates. There is no side-contact switching work during that interval. Preparing and admitting the cohort remain nontrivial interventions.

Read the same reference phase in a separately acquired quadrature bank at launch and end. On each cohort also record the bound-pair, colour and support translation outcomes, keeping incomplete capture as an explicit result. An additional source control after the shorter filter gates on the intact low-rail window without recording the individual bins. In the independent-rail bank that gate is a projection $P_L$. Rechecking local exclusion and admitting only valid occupancy, with projection $C$, gives the selective update $CP_LC$. It need not give a perfectly low-bin result when measured again after exclusion. The source gate does not filter any end reading.

Successive cohorts use the same pre-existing displacement intervals and the same 0.1-bin allowance. A recorded intact joint event is in the low window when the magnitude of each of its three signed bins is at most two. Nothing in that definition assumes these are momenta measured in the observer's effective space.

| Before release | Admitted starts | Intact and low at launch | Intact and low at end | Resolved displacement-ledger mismatch at end |
|---|---:|---:|---:|---:|
| Unfiltered | 100% / 100% | 92.81% / 94.74% | 41.74% / 55.34% | 17.18% / 12.47% |
| Filter through 4 | 58.16% / 74.85% | 81.21% / 81.44% | 56.23% / 68.97% | 10.85% / 3.94% |
| Filter through 4, then gate the low source | 47.05% / 60.25% | **99.72% / 99.12%** | **64.32% / 74.77%** | 11.20% / 5.42% |
| Filter through 32 | 19.74% / 43.47% | 62.67% / 75.68% | 54.13% / 64.82% | 5.85% / 0.98% |

Columns after admission are fractions of all admitted releases, including incomplete captures. Entries list the 18- and 30-port circuits respectively. Admission is conditional on the original three-stock source preparation. Each simulated readout bank has 2,097,152 draws. The source-gated procedure gives about **30.3% and 45.0%** intact, low end receipts per originally prepared start after multiplying the measured admission and end rates. None of the admitted low-window end receipts violates the displacement comparison at the stated tolerance. This would cover only a subset of the releases. The signed cycle ledger is exact modulo the guide length, which does not imply this stronger displacement relation.

Longer filtering sharpens the energy about the booked reference. The generator's RMS detuning in this model changes from 6.224 to 0.0459 exchange units on the 18-port guide and 4.873 to 0.0334 on the 30-port guide. The independent phase banks read a real return contrast of about 0.988 and 0.993 with that longer filter, versus 0.394 and 0.622 without it. The separate near-pure low-bin source gate **broadens** the energy again. Its RMS detunings are 2.663 and 2.772. A narrow input in one of these two readouts does not therefore certify a narrow input in both or a narrow output. The 30-port low-source control retains 89.72% intact in the low window after the side interaction is removed, versus 74.77% with the side open. Thus the open-side loss is not solely an effect of the initial source gate. Turning off that side is an intervention after preparation, not a no-work physical reference.

## Survey the same station mounts independently

Reread the reciprocal bookings around each release station. Using every reciprocally enrolled gateway within that survey patch, send a reference pulse between each pair of guide stations and issue a separate return pulse from the target. Remove the recorded turnaround delay. Store every sampled first-return bin and every no-reply result. Independently check the first supported round trip against shortest enrolled paths, not against the geometry of the rendered guide.

The 15 short-circuit and 45 long-circuit echoes give half-round-trip delays in optical ticks. Fit one chord-per-tick conversion to one-tick baselines and hold out all longer baselines. Chords are computed independently from the source archive's carrier coordinates, both directly on the unit sphere and in the magnified local chart. The held-out largest differences relative to the conversion are **41.0% and 82.7%**. On the 30-port guide, two mounts five echo ticks apart are only **1.626** carrier units apart, while another pair with that same half-round-trip time are **7.244** units apart. A single conversion from first-return ticks to carrier chord cannot pass both.

This rejects a specific ruler candidate, the uniformly scaled first-echo distance as a direct measurement of the carrier chord. No synthetic carrier coordinate is evidence for or against an emergent third dimension. These echoes return from mounted calibration targets, not from the freely released bound pair. Neither the optical drive clock nor the ring displacement hand is calibrated to the receiving observer's proper time. [Prior proper-radar test and requirements](../../spacetime/DISTANCE_RECOIL.md)

Replay from RER with the sibling LDC checkout and its local Level 13 archive and optical engine.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.narrow_open_release --verify
~~~
