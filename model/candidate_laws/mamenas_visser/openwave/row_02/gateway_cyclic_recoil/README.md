# Reciprocal probe recoil on the measured native cyclic band

Both simulated stations read equal and opposite signed winding changes in the gateway mark and a separately clocked probe. On the selected circular lines, the signed probe loss agrees with the signed material clock change at two nonzero kick magnitudes. Reversing the kick reverses the winding transfer. Switching from the upper to the lower material line reverses the energy change. The probe loss and cyclic phase also recover the standing angle by the finite cosine-shell identity. [Design](DESIGN.md) · [Joint counts and independent clock banks](records.json.gz) · [Finite inversion](RecoilBridge.lean)

The experiment uses the two pinned My Passport releases at levels 12 and 13, cells 4194413 and 16777454. Both launch phases and all 46 gateway histories remain in each bank, including gateway losses and refusals of the axial and opposite circular lines. The acquisition checks the cycle labels and full native contact maps from the earlier [cyclic clock](../gateway_cyclic_clock/README.md). The exposure and separate clocks use sixteen padded attempts per booking. Common-tape algebra from the original contact proof gives the same normalized period for each successful tape, even with the probe retained as an external reference.

The probe has its own five-position chart, distinct from the material ports. Independently prepared standards fix each meter's five signed Fourier bins and the signs of the temporal X/Y readouts. A relative phase grating changes the probe arm and translates the two Fourier modes in opposite directions. Each pair enters at (0,0); it leaves at (0,0) on the incident arm or at \((a,-a)\) on the reflected arm. A signed line resolved by the terminal material meter is recorded together with both winding bins. The exact summed cyclic bin is zero. The centred-bin theorem lifts this relation to the ordinary signed sum because that sum lies in [−4,4]. [Joint detector and source preparation](measure.py)

## The measured ledger

Each frequency setting is a pair of positive probe clock frequencies. The two probe arms are calibrated separately with the grating off. The broad grid is fixed before the scan. The fine grid is centred on the observed bright frequency, and selection uses only counts on the resolved output line. Fresh exposures supply the joint winding and material-line records at the held setting. The probe frequencies and the incident and reflected material clocks use independent one- and two-period X/Y banks. The signed clock read of the reflected material uses the actual selected output and the same compiled period with the coupling off.

| Nonzero kick magnitude | Absolute material clock change | Absolute probe clock loss |
| --- | --- | --- |
| One signed bin | [0.93710, 0.93986] | [0.93761, 0.94041] |
| Two signed bins | [2.10197, 2.10503] | [2.10254, 2.10553] |

Intervals use simultaneous 99% counting bounds in radians per scheduled period and enclose both signs, launches, stations and sources. The smallest lower bound on the selected reflected fraction is 0.56417 per exposed start. The finite drive bound gives an energy-line allowance below 0.02615 radians at every winner. The separately resolved probe frequencies lie in \((0,\pi)\), and the incident and outgoing material clocks remain on the same signed domain. The observed differences keep the energy-line allowance away from a whole-turn alias. Parking material translation makes both measured energy differences consistent with zero. Cutting the grating leaves every completed event in the incident arm.

For \(L=160\) contacts, the programmed interaction angle is \(\eta=\pi/(2L)\). The finite detuning theorem bounds the free-period chord of the evolved joint packet by \(4\sin(\eta/2)\). If the reflected line has probability at least \(b\), projection onto that line bounds the magnitude of the near-resonant signed mismatch by \(2\arcsin(2\sin(\eta/2)/\sqrt b)\). This allowance and the separate clock counts compare the bright line's ledger. Other detected lines and drive effects retain their records. [Finite detuning theorem](../../observer_metrology/mass/OpticalRecoil.lean)

## What follows for the shell

On the measured principal circular branch write \(g\) for the standing angle, \(\Delta\) for the positive magnitude of the gain and \(q\) for the measured cyclic phase. The existing phase-shell theorem gives \(\cos(g+\Delta)=\cos g\cos q\). Thus the probe-only estimate of the gain, with its drive allowance, gives \(\tan g=(\cos\Delta-\cos q)/\sin\Delta\). Its intervals overlap the separate standing clock in every active bank. The combined inversion intervals are [0.30894, 0.36285] and [0.31522, 0.35634] radians for the two windings. [Finite cyclic phase shell](../gateway_cyclic_clock/README.md) · [Standing-angle identity](RecoilBridge.lean)

The two signed material clocks also test an ordinary shell with a single conversion \(p=\alpha q\) and standing energy \(g\). That shell would require \(\alpha=\sqrt{|E|^2-g^2}/|q|\). Propagating the raw material and cyclic phase intervals gives [0.97656, 0.98045] at one bin and [0.96044, 0.96256] at two. The ranges are disjoint on this finite chart. The evidence establishes reciprocal impulse and the finite energy-line comparison on the booked band. Applying the physical mass theorem still requires a common physical length and time calibration and a small-winding refinement of the shell.

Replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_cyclic_recoil.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/gateway_cyclic_recoil/RecoilBridge.lean)
~~~
