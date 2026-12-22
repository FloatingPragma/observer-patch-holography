# Signed spatial phase on a retained optical arrival

The 10M routes deliver a lower-gap excitation with a standing spatial fringe in both directions. Across all six routes, the two opposite phase analyzers agree within joint 99% radii of 0.00663 across the gateway and 0.01328 across the receiving aperture. Giving either port one extra local clock turn produces opposite signed fringes. Sharp selection of the final pickup port removes the spatial phase sensitivity. [Replay](__main__.py) · [Observer records](receipt.json.gz) · [Finite fringe identity](SpatialPhase.lean)

## Compare two positions before selecting one collector

Use the six archived retained routes in both source directions at all sixteen held openings. The replay verifies 29,760 original sign bits and 2,880 terminal bits, including the source records used to herald the four material preparations. Choose the lower line, near 0.88044 radians per reference booking, and independently commission its source and receiver clock at each route orientation. The same lower line is the candidate in the shared-gap polarization test. Keep its original preparation gates and the source, gateway and collector comparison signs. [Retained source and cold-arrival ledger](../retained_optical_arrival/README.md) · [Shared-gap polarization test](../shared_gap_polarization/README.md)

Use separate copies for three terminal choices. At the gateway, leave the excitation address unresolved between the outlet and relay. At the receiver, require the donor and outlet to be cold and leave the excitation address unresolved between the relay and pickup ports. For the sharp pickup control, additionally require the relay to be cold. After the local preparation heralds, each two-sign gateway event has probability 1/8. Each three-sign receiver event has probability 1/32, and each sharp pickup event has probability 1/64. These are joint probabilities of the stated event and its complete retained word. The signed location comparison keeps its own bank on each event. It uses the same energy line at either aperture port.

## Distinguish a standing fringe from a signed spatial phase

Let $a,b$ be the two location amplitudes on a heralded aperture, normalized so their squared magnitudes sum to one. Project onto $(|1\rangle+e^{iq}|2\rangle)/\sqrt{2}$ in one bank and onto its opposite-phase version in another. The difference of the bright probabilities is $2\operatorname{Im}(\overline{a}b)\sin q$. The two phases at $q=\pm\pi/2$ give an orthogonal pair. The separate comparison at $q=\pm\pi/3$ also resolves the real part of the interference. Each bank retains the preparation count at every opening, the bright and dark outcomes by signed word, and the other dispositions. The finite Bernoulli radii condition on the recorded arrival counts and cover both laboratories simultaneously. [Signed phase identity](SpatialPhase.lean)

The native gateway and receiver branches have $b=s a$ exactly, with $s$ the last comparison sign. Their parity-corrected even fringe at $\pm\pi/3$ has simultaneous lower bounds of 0.49287 at the gateway and 0.48520 at the receiver. The predicted value is one half. The odd difference vanishes for every real test phase by the finite identity. The sampled intervals contain zero for both tested phase magnitudes, both travel directions and every booked sign history. Selecting a sharp pickup sets $a=0$ and removes the inter-port fringe.

## Change one clock while keeping the aperture fixed

Apply one extra independently calibrated reference turn to just one of the two location branches. Relative to the ground on that port it contributes the measured lower-gap phase. Moving the same exposure to the other port changes the sign of the odd fringe. This clock-only control gives simultaneous lower magnitudes above 0.6599 across the gateway and 0.6525 across the receiver, over both phase settings and all held signs. The expected parity-corrected contrast is $\pm\sin(0.88044)\sin q$. The sharp pickup agrees with zero even under this control. The applied local reference turn is part of the control. It changes a phase without changing the occupied locations. [Independent reference instrument](../../../../row_09/native_energy_transfer/README.md)

The aperture comparison reads signed spatial phase in radians per baseline on the same retained lower-gap mode. The measured coherence is set by the comparator sign, with no resolved directional phase on these apertures. A physical momentum assignment requires an independently ranged translation on the same arrival that distinguishes propagation from a phase set by local clock readings. The photon composition also requires a transverse pair and the measured dispersion of that pair. [Finite light-signal premises](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Run from the research root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.retained_momentum_aperture
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/retained_momentum_aperture/SpatialPhase.lean)
```
