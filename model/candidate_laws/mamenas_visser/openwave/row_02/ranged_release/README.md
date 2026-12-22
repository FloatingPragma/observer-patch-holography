# Ranged recoil and flight on the same charged release

The two aligned level-202 releases give a signed impulse and a matching clock-to-battery work balance on a supplied coherent guide. The same admitted preparations on the same five-port loops have identical native position statistics for the two unit impulses and zero. The guide's two held momentum magnitudes also require different masses under one ordinary mass shell. [Protocol](DESIGN.md) · [Full grouped detector records](records.json.gz)

## What observers range and record

The input is the original charged line after the two retained signs and the aligned work receiver, at sweeps 48, 500 and 1,000. The receiver packs the two admitted marked addresses with the same ordering of the marked and clear orbitals. It uses three additional prepared clear ports for each loop. The range test uses the loops \(0\to7\to6\to2\to11\to0\) and \(0\to1\to9\to4\to11\to0\). Across both stations, all 40 directed-echo banks give two ticks per completed round trip, with 40,942 correct echoes, 18 erasures and zero wrong replies. Cutting the link removes every authenticated reply. Each loop edge therefore gives one half-return tick on the commissioned echo clock. This is the chart spacing used to convert the separately read one-site translation phase to a momentum in reciprocal chart units, with \(\hbar=1\). [Authenticating return times](../../row_20/independent_rod/README.md) · [Matched charged and work release](../released_energy_receiver/README.md#separate-switch-and-reset-records)

The joint work receiver admits zero incident material winding and retains every refusal. Each admitted kick leads to separately read material and support bins \((q,-q)\) for \(q=0,\pm1,\pm2\), without a wrap. At sweep 1,000 each of the four station–route panels records about 26.8 million admitted starts per setting out of \(2^{28}\) original starts. The kick is a guarded exchange between the cold and moving words, with two independently clocked battery levels. Its inverse after seven hold ticks restores both zero winding readings and the initial battery word. The supplied support has a calibrated zero energy gap, and the earlier switch and reset records remain indexed by the two launch signs.

| Kick magnitude | Momentum magnitude in the calibrated chart | Computed free guide gap in radians per appointment | Inferred ordinary-shell mass interval in chart units |
| --- | ---: | ---: | ---: |
| 1 bin | \(2\pi/5\) | 0.138197 | [5.593, 5.694] |
| 2 bins | \(4\pi/5\) | 0.361803 | [8.518, 8.578] |

The free clock is read on matched fresh arrivals after the kick contact is disconnected. Its comparison with the independent battery readings bounds the work residual within **±0.00216 radians per appointment**, including the support gap and the zero-winding reference. The ranges enclose both signs, routes and stations at simultaneous 99% coverage. In the dimensionless chart convention \(c=1\), the ordinary mass-shell identity gives \(m=(p^2-g^2)/(2g)\) from momentum \(p\) and moving-minus-rest gap \(g>0\). The two intervals are disjoint. These readings establish work closure on the supplied guide and reject a single ordinary-shell mass for those measured gaps and that chart. [Calibrations, bounded exchanges and clock comparisons](measure.py) · [Finite mass inference theorem](../charged_recoil/ChargedRecoil.lean)

## Hold the flight through two read times

For the flight comparison the coherent receiver admits the three central winding bins. At sweep 1,000 the supplied guide's signed first position harmonic for the plus/plus launch word has magnitude **0.04144** after three ticks and **0.07376** after seven, per original start. The two applied unit impulses give opposite signs. The native position statistics are exactly the same for either kick and zero on both loops, including the selected launch-word and input-line bins. The supplied guide with a readable kick-transfer word also has zero signed density contrast. That record distinguishes the three momentum components by their distinct work transfers, so their cross terms cannot contribute to the position probabilities. The sharp zero-winding work arm admits one incident bin and does not require that coherence.

For one retained native contact, let \(Q_i,Q_j\) be the two local marked-sector effects. Both booked turns commute with the two effects. Summing the two SWAP-sign projectors maps either terminal effect to \((Q_i+Q_j)/2\). The replay checks this local identity on the full two-port material space for every edge of both loops. Uniform offers therefore transform the recorded position probabilities by \(I-L/10\), where \(L\) is the cycle Laplacian. All three phase challenges have the same initial position probabilities. Induction gives the same native position law at every hold on this offered process. The supplied guide uses a different evolution, \(e^{-itL/10}\), and the closed phase comparison resolves its directed flight. The native attenuation factors alone leave a free energy gap undetermined. [Native finite contact identity](../ordinary_dispersion/README.md) · [Ranged release acquisition](measure.py)

A native phase-preserving continuation with calibrated energy and its own actuator work remains the premise for a physical momentum–energy attachment. The comparison preserves the previous endpoint and switch evidence and supplies the failed mass-shell test on the guide. OW-02 remains Partial. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion)

The matched-tape follow-up preserves a wound packet on selected native exchanges through five- and seven-port circuits. Its opposite-winding clocks cancel the signed translation phase and give a null even gap relative to the standing orbital clock. The supplied even-phase control resolves a nonzero gap on the same tape. [Matched native flight](../matched_native_flight/README.md)

## Replay

Run from the repository root with the authenticated center export and certified pilot topology. The replay checks the original 24,000 center bits. The fresh ranging, phase and material banks are two separately seeded draws from the specified finite instrument laws.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.ranged_release.measure \
  "$LONG/center.records.json" "$PILOT/pilot.topology.npz"
~~~
