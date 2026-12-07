# An electric reader for a freely moving charge beside the weighed source

On the same two-site guide that previously carried an electrically silent vacancy, an independently released red single now produces a measurable electric mark. A receiver beside the guide can predict its probability from the local clock and the signed incident winding. The stationary source’s even and odd levels differ by one material-energy unit. Their held guide and signal probabilities coincide at every exposure on this apparatus. Two further preparations give the same terminal mark at the same time while their material currents flow in opposite directions.

## Preparation and record

The dimer consists of owners 82 and 94 on Level 2 and 1597173372 and 1597173375 on both Level 202 cuts. Its exchange parity distinguishes the two stationary sources. All trials use copies on the registered contacts. The readout reconstructs every one of the 64 fine openings underlying the four original birth orientations. It reads the pinned manifests on all three panels and checks that the source–guide load contact remains enrolled. [Original parity weighing](../../stress/PARK.md) · [Guide and neutral release](../../common_geometry/matter/README.md)

An enrolled sequence exchanges a pre-existing red single with the upper single at the outer guide station, restoring all intermediate stocks. The source and guide each retain one live exchange. The guide has no further steering during the material dwell. The red stock and upper medium both have load one, and the red stock carries one extra third of the calibrated electric charge. The outer and inner sites are 81 and 83 on Level 2, 1597173338 and 1597173361 on Level 202. The receiver reads the oriented electric seam 83→82 or 1597173363→1597173361. Both are different from the guide bond.

Before release a closed series of native swaps writes a signed winding on the rail face. The readout borrows an existing red reserve and returns it. It checks that the winding restores all stocks, including either possible charged-tag location. The three preparations put initial oriented rail flux \(F=-1,0,+1\). During the free material dwell the two curl updates are held. At its end the material is parked and a single electric curl step reads the tag. Conditional on its being at the inner site, the receiver’s seam differs from the matched outer-location baseline by exactly +1/9 on Level 2 and −1/9 on Level 202, in the record’s charge-third flux units. Before the curl step the seam difference is zero. A parked guide or a reserve left outside the guide gives no excess hit. The terminal pulse is an electric readout of position on a booked sequence. It has no measured moving-reflection frequency.

## Predict the signed-pilot response

In the basis (source left / right) × (tag inner / outer), the full four-state native generator, after a common energy has been removed, is the sum of two commuting terms:
\[
 H=(-X/2)\otimes I + I\otimes
 \begin{pmatrix}\delta&-1/2\\-1/2&0\end{pmatrix},
 \qquad
 \delta=((F+1)^2-F^2)/2=F+1/2.
\]
The program applies the complete electric, load and exchange terms to every fine opening, checks closure and compares every matrix element. The retained source energy gap is one. Neither the guide position nor its electric pointer distinguishes source parity under this generator. The contrast with the earlier vacancy is informative. A vacancy changes the load of the nearby source contact and its held arrival probability changes with the source parity. The red single instead changes the rail flux while preserving both load terms. [Finite energy and marginal identities](ChargedReader.lean) · [Source-contact calibration with a vacancy](../../common_geometry/README.md)

For an outer launch, the predicted inner probability after local exposure \(t\) is \(\sin^2(t\sqrt{1+\delta^2}/2)/(1+\delta^2)\). The two-gap material clock has a nominal dwell of 0.75 port time units. Its independent phase counts supply the interval used by the predictor. A sharp inner-stock reading and a different electric seam reading on fresh copies test the forecast independently. Each count panel uses \(2^{24}\) simulator replicas. The interval calculation covers 192 binary frequencies jointly at 99% by a union bound, conditional on the specified instrument.

| Source, −1 versus +1 winding | Level 2 electric hits | Level 202 r3000 | Level 202 r7904 |
|---|---:|---:|---:|
| Even, −1 / +1 | 13.255% / 12.057% | 13.255% / 12.047% | 13.263% / 12.021% |
| Odd, −1 / +1 | 13.260% / 12.041% | 13.246% / 12.050% | 13.246% / 12.040% |

All 36 held site and seam comparisons overlap the clock-based forecast intervals. All three panels resolve the winding effect. On the radius-3,000 cut the even-source electric readings differ by 1.208 percentage points. On matched copies the outer guide station reads the two signed windings on its own private seam at appointments 0 and 4. The inner guide station reads them on its private seam at appointments 1 and 5. Delaying the second mark changes its arrival to 6. At the outer and inner guide stations, independent local phase hands with the supplied common exposure per field step give inner/outer ratios 0.99138–1.00758 (even) and 0.99225–1.00847 (odd), rounded outward on that cut. Deliberately increasing the inner hand’s gain by 3% moves the ratio to 1.02163–1.03807. These calibrations resolve a percent-scale intervention. The hands have no independently established proper-time attachment here. [Raw intervals, placements, winding lengths and counts](readings.json)

## Does the bright mark determine a crossing velocity?

On matched copies let the charge evolve freely to the same dwell, then park its exchange for the same additional phase exposure \(\pi\). The two holds use windings 0 and +1, followed by their respective inverse windings. Both restore the flux preparation apart from the moving charge’s own record. Their net relative phases differ by \(\pi\). Therefore both terminal location distributions and both receiver-field distributions agree, with inner probability 0.1325759670. When exchange resumes, a pair of opposite native quarter-turn analyzers reads inward probability currents **−0.06628798** and **+0.06628798** per port time unit. At radius 3,000 the independent count intervals are [−0.0669590, −0.0658371] and [+0.0656553, +0.0667772]. The current can be read from the retained matter coherence. A terminal field mark with the same two-point distribution in both arms cannot label its direction. This control modifies the phase at readout.

The stationary clocks never resolve an inward lapse gradient on this source. The charged detector adds a position-sensitive electric reading with a changing current control. The comparison still lacks a measured moving-reflector Doppler ratio, a calibrated physical distance and a source-normalized gravitational potential. It supplies neither a new source mass calibration nor a grade change for OW-26.

## Reproduction

From the research repository root or extracted research packet, the default command rebuilds every generator, transfer, local clock, field reading and held control from the deposited material. The sample retains the three neighbours, enrollment votes, reciprocal ranks and completion byte for every owner read. To reacquire it, add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"`. Both Level 202 cuts give identical sampled fields.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.release.charged_reader.measure
(cd Lean && lake env lean -j1 ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/release/charged_reader/ChargedReader.lean)
```
