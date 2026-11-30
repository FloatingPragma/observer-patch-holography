# Cold receiver and switching work after optical release

On both archived Mamenas–Visser cycles, an independent cold receiver distinguished the standing upper circular line from both moving magnitudes after the optical grating was disconnected. Both stations found the same peak for either sign of winding. On the hot events the material returned to zero winding, the support took the original signed winding, and the switching store lost the receiver gain within the counting bounds. [Frozen design](DESIGN.md) · [Joint counts](records.json.gz) · [Independent decoder](verify.py)

The release uses the two extended cycles from My Passport at levels 12 and 13. Each station uses both recorded launch phases and retains all 46 source histories. Four bins keep source misses, preparation timeouts, other preparation outcomes and receiver timeouts in the original-start ledger. The conditional hot fractions below count upper circular events among completed receiver attempts following the declared release. [Extended cycle provenance](../extended_cyclic_recoil/README.md) · [Release and receiver acquisition](measure.py)

| Observer comparison | Standing | Winding ±1 | Winding ±2 |
| --- | ---: | ---: | ---: |
| Selected receiver ladder step | 0 | 781 | 1,781 |
| Hot upper-line fraction, refocused switch | ≥0.99953 | [0.87448, 0.89067] | [0.79279, 0.81647] |
| Independently clocked receiver gain | 0 within counting bounds | [0.958395, 0.958471] | [2.185577, 2.185654] |
| Scheduled material phase drop | 0 within counting bounds | [0.957849, 0.959435] | [2.185242, 2.187027] |

Intervals enclose the simultaneous 99% count bounds across both donors, stations, launch phases and relevant winding signs. Frequencies are in radians per padded period. The full hot-line tuning grids retain all outcomes. The separate material-clock drop agrees with the receiver resonance within the finite pulse allowance of at most 0.003446 radians per period. The moving upper-line response is weaker by a factor greater than 1,317 in both controls: letting the switching store run and pausing the material appointments. The zero-gap standing response survives both controls. Cutting the contact gives zero hot events at the matched +2 setting. [Selection, calibration and control bounds](verify.py)

Independent translation readings give $(m,0)$ on the incident material and support, and $(0,m)$ on the hot branch. The supplied relative-position contact preserves the local rung and one recorded material charge. In the metered arm the receiver goes from 0 to $d$ and the switch from 4096 to $4096-d$ in the same terminal record. The support energy gap is consistent with zero. The independently clocked receiver-plus-support gain minus the switch loss lies within ±0.000113 radians per period. The refocused and bare instruments have the same exact count law on this construction. [Contact and explicit switching store](brake.py) · [Finite winding and energy identities](ReleasedEnergy.lean)

The finite energy implication is that material energy loss equals receiver gain minus switch loss plus the net gain in every other apparatus port. The measured terms leave the material loss equal, within the stated bound, to that other-port gain under the full balance premise. The timed switching and preparation controls still need a complete work accounting. The scheduled material phase drop is a resolved frequency observable on the same branch. **OW-02 remains Partial.** To attach isolated kinetic energy, use matched standing and opposite-winding releases with a fixed passive contact, and read the charged arrivals and full work balance on the same events. The opposite windings permit a zero total impulse control without sending momentum to a winding support. [Energy balance theorem](ReleasedEnergy.lean) · [Physical mass-shell premise](../charged_recoil/ChargedRecoil.lean)

The uncompressed detector receipt has SHA-256 **61071f99ddac5ca4b31f1bbcb9a32fc47f5ba7c1a6c960fea2822499354b564d**. Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.measure
.venv/bin/python -I -B -W error model/candidate_laws/mamenas_visser/openwave/row_02/released_energy_receiver/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/released_energy_receiver/ReleasedEnergy.lean)
~~~
