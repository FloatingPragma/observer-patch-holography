# Does replacing a light antiquark cost the same energy next to charm and bottom?

Two observers timed four colour-singlet production lines with the same native seam bookings. On the additive source they found that replacing one light tag by another costs the same five meter spacings alongside either heavy tag. Calibrating those five spacings to the physical charm-meson splitting predicts **98.690 and 98.691 MeV/$c^2$** for the bottom-meson splitting. The measured neutral B masses give **87.21 MeV/$c^2$**. The four candidate channels therefore fail this physical comparison on their specified production apparatus. [Frozen assignment and protocol](PROTOCOL.md) · [Joint work and colour counts](results.json)

| Two-station measurement | Lab A | Lab B |
| --- | ---: | ---: |
| Original integer line labels for $D_s^+,D^+,\bar B_s^0,\bar B^0$ | 18, 13, 16, 11 | 18, 13, 16, 11 |
| Coarse continuous interval for bottom/charm splitting ratio | [0.77492, 1.29075] | [0.77342, 1.29290] |
| Refined ratio, additive source | 1.000002 [0.99989, 1.00012] | 1.000015 [0.99990, 1.00013] |
| Refined ratio, +3 contact on charm–strange | 0.625003 [0.62494, 0.62506] | 0.625000 [0.62494, 0.62506] |
| Refined ratio, $-1/2$ contact on bottom–strange | 0.900004 [0.89990, 0.90011] | 0.899998 [0.89989, 0.90011] |

The physical ratio is 0.883676. Its comparison interval from the reported mass uncertainties is [0.88140, 0.88595] using a conservative one-standard-deviation box. Thus the old five-tick detector counts alone admitted the physical ratio when the gap was allowed to vary continuously. The longer interferometric read resolves the discrepancy. [Original two-site spectroscopy](../../../../../experiments/mamenas_visser_family_measurements/quarks/mass/README.md) · [PDG charm splitting, page 68](https://pdg.lbl.gov/2026/tables/rpp2026-sum-mesons.pdf#page=68) · [Neutral B mass, page 107](https://pdg.lbl.gov/2026/tables/rpp2026-sum-mesons.pdf#page=107) · [Strange neutral B mass, page 140](https://pdg.lbl.gov/2026/tables/rpp2026-sum-mesons.pdf#page=140)

## What the four readings measure

Use the pseudoscalar charm states $c\bar s$ and $c\bar d$. Use the charge-conjugate neutral B convention $b\bar s$ and $b\bar d$ so the two subtractions replace the same light constituent. Write $E_{h\ell}$ for the corresponding singlet formation reading on heavy dial $h$ and light dial $\ell$. The experimental mixed difference is
$$
R=(E_{cs}-E_{cd})-(E_{bs}-E_{bd}).
$$
If $E_{h\ell}=aH_h+aL_\ell+z$, all unknown constituent costs, the common offset and the common scale cancel. On a rectangular table, zero mixed differences through a chosen row and column are also sufficient for such an additive representation. A pair contact $K_{h\ell}$ contributes exactly $K_{cs}-K_{cd}-K_{bs}+K_{bd}$. Both labs re-decoded all 36 original spectra directly from their joint count arrays. Every one of the 225 choices of two rows and two columns gave zero on the designed integer grid and admitted zero continuously. Permuting the flavour assignments inside this additive table cannot generate the physical mixed difference. [Finite rectangle identities](MesonRectangle.lean) · [Count-only reconstruction](__main__.py)

The executable flavour assignments are c=C, b=F, anti-d=D and anti-s=E. All four source pairs were excluded from the additive training row and column in the production experiment. These dial names do not have established weak-flavour tags or pseudoscalar spin/parity measurements. The construction encodes different heavy and light occupancy energies. The singlet and the integer gap can be measured jointly with a powered work contact. All four corresponding native controls without that coupling gave zero meter discharges at all 26 tested frequencies. That receiver therefore gives no native meson rest-energy reading. [Material source and endpoints](../../../../../experiments/mamenas_visser_family_measurements/quarks/mass/README.md) · [Local colour and charge measurements](../../../../../experiments/mamenas_visser_family_measurements/particle_properties/colour_matter/README.md)

## How two independent stations resolve the continuous gaps

Each calibrated pulse coherently connects a charged work meter and its tagged product source to a depleted meter with a trace-singlet pair. Between two balanced pulses, the two paths evolve at their own reference and production-gap frequencies and the actual native endpoint rotations transport the colour frames. The second pulse uses the transported frame and the source’s preparation label. The two independent stations have different charts, detector draws and recorded accepted-tick patterns. The source controls, the return pulse and the static occupation energies are supplied. [Detector construction](__main__.py) · [Instrument checks](test_mesons.py)

For a hold of $t$ ticks and reference $u$, let $\theta=t(E-u)$. The two terminal work-depletion probabilities are $(1-\cos\theta)/2$ and $(1+\sin\theta)/2$. The reader extracts both signed quadratures from its counts. It lifts each phase modulo $2\pi$ using its independent coarse interval and holds of 1, 4, 16 and 64 ticks. A held appointment at 79 tests the resulting frequency. Every setting retains all 131,072 source launches in each of four aligned colour bases. The simultaneous lower bounds on the converted trace-singlet fidelity exceed **0.9612** across both labs and all named contacts, including the held times. A disabled source and read pulse gave zero discharges and failed the coherent quadrature test in each lab. The new signed means share a 99% counting allowance including the two additional coarse scans. Combining with the source’s independent 99% coarse allowance gives at least 98% joint counting coverage. The physical mass measurements have their own quoted uncertainties. [All coarse and held readings](results.json)

The additive source gave $R=-0.000011$ and $-0.000074$ meter spacings, each compatible with zero. The archived charm–strange contact gave $R=2.99997$ and $3.00000$. A separate half-unit reduction of the bottom–strange cost gave $R=0.49998$ and $0.50001$. Both ordinary coarse detectors refused a single integer line on that off-grid material. Both interferometers recovered it. Using only the physical charm splitting to set the unit on each instrument, these controlled contacts predict **61.682 / 61.681** and **88.821 / 88.821 MeV/$c^2$**, respectively, for the bottom splitting.

## What the physical meson masses require

The PDG reports the fitted charm splitting $m(D_s^+)-m(D^+)=98.69\pm0.05$ MeV/$c^2$. Its neutral masses $m(B_s^0)=5366.93\pm0.10$ and $m(B^0)=5279.72\pm0.08$ MeV/$c^2$ give 87.21 MeV/$c^2$. Using the neutral B masses avoids substituting a differently defined B reference. The physical mixed difference is **11.48 MeV/$c^2$**. With unknown correlations, the sum of the three quoted standard deviations bounds its standard deviation above by 0.23 MeV/$c^2$. The individual tabulated masses 1968.35 and 1869.66 MeV/$c^2$ also reproduce the fitted charm difference. [PDG charged D mass, page 39](https://pdg.lbl.gov/2026/tables/rpp2026-sum-mesons.pdf#page=39) · [PDG meson mass summary](https://pdg.lbl.gov/2026/tables/rpp2026-sum-mesons.pdf)

If the physical charm difference fixes the measured five-spacing unit, the observed four-meson combination would require a mixed contribution of **0.5816 meter spacings** on this normalization. Combining the model’s measured charm interval with the conservative physical one-standard-deviation input boxes gives 0.5702–0.5931. This value is inferred from the empirical target. A predictive law would have to generate that contribution with its physical flavour and detector assignments fixed independently. Binding, kinetic energy and any flavour-dependent electromagnetic contribution can enter the total pseudoscalar energies. The recorded rectangle constrains their combined dependence on the pair. It does not separately determine any individual running quark mass. [Quark mass conventions](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-quark-masses.pdf)

From RER, run the following commands.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.mesons --check
.venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/observer_metrology/mesons
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/mesons/MesonRectangle.lean)
~~~
