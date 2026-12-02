# Energy, range and composite readouts on Reciprocal Seam v3

## Two measured detector separations

On the Level 202 certified core, 90,788 formed-half bookings reunited the active detector with its original partner. In another 74,107, the two observing stations were two mutually enrolled links apart through the source. We verified the signed formation receipt, reciprocal links, receiver's active detector copy and original partner's passive detector copy. The transferred half travelled one source-to-receiver link in each experiment. A change in separation **between the two detectors** is measurable even when the path of the active signal has fixed length. [Counts and named observers](range-energy.json) · [Replay](range_energy.py)

| Level 202 measurement | Reunited detectors | Detectors two links apart |
|---|---:|---:|
| Idle Z/Z pair, opposite code-charge readings | 66 / 66 | 53 / 53 |
| Single-port pulse, opposite Z/Z readings | 1,483 / 1,543 | 1,217 / 1,270 |
| Receiving station that issued another booked material signal | 0 | 0 |

Across all 157 common chart and pulse settings, the recorded outbound and return exposures were exactly the same at the two separations. A single pulse produced equal components on 60 and 53 trials, respectively, against zero equal components in the idle controls. The probes register changes in the pair's internal comparison. The exposures time their booked operations. These records supply neither a clocked material flight across two different ranges nor a change in work with separation.

## Which energies can this appointment distinguish?

On the registered formed half, the measured joint probabilities depend on the carried operation W through WσW†. On the held-code stock, each binary return probability uses the product of one trace amplitude with another conjugated amplitude of the same operation. Both probability laws cancel a common phase exactly, on both the raw and corrected arms. This includes any phase φ(r) that a proposed *scalar* interaction adds on a booked route of separation r. The arm's timing hand is a separately prepared clock. If that clock, the signed controls, route and booking probabilities stay fixed, the observations are identical for all such φ(r). Offsets that change internal level differences, paths, rates, interference with a separate propagation arm, or recoil can change the observer records. The test places no bound on such mechanisms. [Detector probability laws](../coupled/make_tables.py) · [Meter and clock fields](../coupled/row_schema.json) · [Mobility and rest-energy audit](../v3/observer_tests/matter/ELECTRON_SEARCH.md)

## Reassessment of the earlier partial routes

Each entry names the v3 measurement that would distinguish the earlier proposal on its actual observer interface. The electric and colour charges here use separately calibrated code probes. [Interval Echo scorecard](../../interval_echo/SCORECARD.md) · [Mamenas–Visser scorecard](../../mamenas_visser/SCORECARD.md) · [OpenWave criteria](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#simplest-test-per-criterion)

| Row | Available v3 observer evidence | Missing comparison for this route |
|---|---|---|
| 2 · Electron rest energy | An added inverse repair can empty a tagged charged component into a receiving double. An added launch moves the stock two gateways. Its subsequent quiet primary contacts leave it at the commanded stop. | Independently determine the reservoir cost or measure momentum exchange and kinetic work on the same released excitation. [Recoil experiments and rest-energy criterion](row_02/README.md#recoil-on-the-tagged-level-202-stock) |
| 5 · Magnetic moment | Reversing or introducing a port pulse changes an internal weak response. | Rotate a physically identified spin in a calibrated magnetic field, read the splitting or Larmor frequency, and normalize by charge and mass. |
| 13 · Three-quark binding | The prepared code resolves fractional colour-sector electric response. The native formation readout identifies a weak pair. | Read three charged colour constituents on one released bound object and compare breakup with separated fragments. |
| 14 · Baryon profiles and masses | Signed face walks and charge components are measurable. | On identified proton and neutron candidates, compare rest energies and charge density at independently measured radii. |
| 16 · Deuteron | Two-site code charge correlations survive the two-link detector separation. | Measure proton–neutron binding against breakup and the electric quadrupole of that same composite. |
| 17 · Nuclear structure | Finite signed repair components have a census. | Resolve excitation-energy differences and halo survival times on preparations with identified nuclear constituents. |
| 20 · Coulomb force | On the earlier v3 Level 2 control, reversing the prepared equal-total-load source changed zero of 191,520 matched exterior probe comparisons. The new pair charge reader works at two detector baselines. | A source-dependent phase relative to an independent arm or a signed recoil at several calibrated source-to-probe distances to test the potential. |
| 21 · Lorentz covariance | The pair audit locates detectors two links apart, while their timed active paths are each one hop. | Range the same released signal and a null reference with local clocks in independently moving frames. |
| 22 · Confinement | A fractional colour-code response is now measured, including preparations with locally quiet seam contours. | Measure work of separating physically formed colour endpoints versus independently measured separation and check released fragments. |
| 23 · Running coupling | A single-port drive changes the internal comparison. The booked source-to-detector range is fixed. | Measure the same calibrated charge response at independently resolved momenta or source ranges and compare with a constant-interaction control. |
| 31 · Hydrogen-like levels | The registered hand supplies a reproducible instrument frequency. | On one bound charged pair, read transition frequencies and held-out spacings of orbital states. |

The new experiment supports the charge comparison at two detector baselines. Each listed full benchmark remains open on this registered v3 instrument. For rows 2, 16, 17, 20, 22 and 31, a phase read comparing two different material evolutions with a common coherent reference is one reusable experimental addition. A named composite and independent spatial or energy calibration are still needed where the row requires them. [Charge calibration](row_01/README.md) · [Fractional response](row_12/README.md) · [Exterior electric and clock comparison](https://floatingpragma.ai/experiments/reciprocal-seam.html#forces)

From the RER checkout, with Python 3.11 or newer and NumPy, run the following command against the published radius-3,000 material directory. It verifies all five source digests.

~~~sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/range_energy.py /path/to/level202-r3000/material --verify
~~~
