# Vacuum-relative phase on a ranged cold optical arrival

The lower line arrives with a resolved real fringe on all six held paths. Its phase relative to vacuum includes zero at four cold stops and after zero, one, three or seven extra positive offers. The simultaneous absolute bound at the third owner is 0.04041 radians. An extra calibrated local clock turn resolves either sign of the phase. Both routes into each common pickup carry one polarization line with positive longitudinal weight. [Replay](__main__.py) · [Observer records](receipt.json.gz) · [Finite identities](CarrierPhase.lean)

## Keep a vacuum reference through the native retained transport

Use the six held 10M paths through two independently ranged gateways and all sixteen opening records. Prepare the original donor in an equal superposition of its ground and monitored lower line, with the other six ports ground. Offer the same native retained positive emission as for the lower line and herald the donor cold. Leave the outlet energy unresolved so that the vacuum reference survives. Use the same all-plus rebookings and cold-location checks that carry the occupied line through the two gateways. The reconstruction verifies 29,760 archived sign bits and 2,880 detector bits. [Original cold transport and ranges](../ranged_optical_steps/README.md) · [Certified observer records](../closed_return/README.md)

Before the cold cut at stops one through four, repeat the last positive comparison zero, one, three or seven times. In a separate reference arm, the observer runs a calibrated lower-line Ramsey clock through one turn per additional offer. Its phase reads the accumulated reference advances modulo $2\pi$, with the turn count retained. The reference is uncoupled from the transported material. The postlaunch positive turn on the transported material is idle. Its repeated SWAP-plus projection acts on its own range, independent of these reference advances. [Finite repetition identity](CarrierPhase.lean) · [Independent clock read](../../../../row_09/native_energy_transfer/README.md)

At each stop, keep the cold locations and admit either the vacuum or the hot right-hand port. Read that port against its local ground in two Ramsey quadratures. An independent cohort resolves the ground and lower-line probabilities. The positive branch gives amplitudes $1/\sqrt{2}$ in the vacuum and $2^{-m-2}/\sqrt{2}$ at the read port after $m$ shifts. The interference decreases in magnitude by a real factor. The exact transported phase relative to that reference is zero for every stop and wait. [Ramsey interference scaling](CarrierPhase.lean)

## Compare ranged arrivals and the independent clock control

The source-to-middle chords are $9.81071\times10^{-62}$ and $1.08449\times10^{-61}$ in normalized radius units. The second chord is shared. At each wait compare the final phase on the two paths into the same named pickup. The simultaneous bound on the absolute matched difference is 0.07322 radians. The upper bound for any single final passive phase is 0.04041 radians. These counts preserve preparation refusals and cold-selection refusals. The phase comparison uses the finite native selected booking schedule and its reference clock.

On separate runs give both aperture locations the same extra local reference turn or its inverse. A single excitation acquires the calibrated gap relative to the two-location vacuum while the location probabilities agree. Both directions resolve above 0.84231 radians at simultaneous 99% coverage. The independent lower-line gap intervals lie within 0.87636–0.88481 radians per reference turn. This control supplies a known phase and tests the same arrival analyzer.

## Compare one pickup on both paths

At ports 0, 2 and 11 of row 7,961,449, compare the occupied lower line using either path's linear polarization analyzer on the same named pickup. The two rays differ by a sign and have the same polarization projector. The two simulated banks give 413,608 own-reference and 413,983 cross-reference matches, with zero mismatches. The independent center chord of the shared second gateway gives a longitudinal probability of 0.26024688, with a simultaneous lower bound of 0.24035. The arrival provides a single polarization direction on this port. [Ray probability identity](CarrierPhase.lean) · [Independent chord analyzer](../../../../row_29/emitted_plane/measure.py)

The retained schedule preserves a launched phase and supplies a clocked local control. The measured passive return has zero accumulated vacuum-relative phase on this readout. A free photon identification needs a native propagation clock that resolves the mode's frequency at independently measured physical momenta, and a common-frequency transverse pair on the same received mode. [Finite light-signal premises](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Run from the research root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.cold_optical_carrier_phase
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/cold_optical_carrier_phase/CarrierPhase.lean)
```
