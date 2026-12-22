# OW-31 method

**Scope**: The observations are simulated on the named Mamenas–Visser instrument. The outcome laws, seeded sample counts, detected local events and consequences of composing calibrated operations have distinct denominators. The hydrogen-like spectrum is established on the specified radial apparatus. The independent origin of the radial coupling, charge admission and far collector that give the successful law-level prediction remains open.

Four standing levels on the 479-contact radial probe give binding fractions 0.245491, 0.108445 and 0.059999 at the far collector. All three agree within 5% of the hydrogen series. On a separate full three-coordinate probe the first two dipole-visible transitions depend measurably on which previously calibrated exchange clock is used. [Laboratory method and numerical uncertainty](reading/README.md) · [Finite theorem with its hypotheses](reading/PROOF.md)

For the radial mode, anchoring only on 1s→2s gives 97200.1 and 102481.9 cm⁻¹ versus the measured 3s and 4s values 97492.2217 and 102823.8530. Separately, for the full cubic dipole probe, the measured ground-to-2p and ground-to-3p J=½ wavenumbers are 82258.9191 and 97492.2112 cm⁻¹, with limit 109678.7717 cm⁻¹. Their ratio is 1.185187. An optional anchor for one transition is a calibration of the overall unit only. [NIST neutral-hydrogen term levels](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable5.htm)

The source-off, parked-coordinate and finite-source clocks change the radial observations. An independent cubic source uses both historical kinetic angles; reversing its hand makes the work positive. Parking the balanced native gate breaks the three-address coincidence operation. [Controls and falsifiers](CONTROLS.md) · [All local source and raw records](source.tar.gz)

[Independent full three-coordinate probe, dipole readout and local coincidence test](reading/CUBIC_README.md) · [Cubic design](reading/CUBIC_DESIGN.md)

## Equations in the attached code

- cubic_coincidence.py · [apply](reading/cubic_coincidence.py#L15) · [sharp](reading/cubic_coincidence.py#L23) · [cnot](reading/cubic_coincidence.py#L40)
- cubic_readout.py · [histories](reading/cubic_readout.py#L8) · [work_banks](reading/cubic_readout.py#L53)
- cubic_spectrum.py · [hand](reading/cubic_spectrum.py#L19) · [hit_field](reading/cubic_spectrum.py#L25) · [representatives](reading/cubic_spectrum.py#L37)
- far_green.py · [heat](reading/far_green.py#L8) · [axis_heat](reading/far_green.py#L40)
- headline.py · [certify](reading/headline.py#L13)
- instrument.py · [native_split](reading/instrument.py#L18) · [phase_bank](reading/instrument.py#L45) · [angular_error](reading/instrument.py#L54)
- source.py · [axis_field](reading/source.py#L11) · [first_rail](reading/source.py#L42) · [folded_index](reading/source.py#L77)
- spectrum.py · [layers](reading/spectrum.py#L8) · [apply_layer](reading/spectrum.py#L12) · [diagonal](reading/spectrum.py#L19)
