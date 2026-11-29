# What the sphere donor records around a face

Two simulated laboratories sent the naturally formed level-12, cell-4029, port-3 mark around closed routes. **They distinguished the order of two faces on all ten pairs, and distinguished all five immediate round trips from staying parked.** On the same marked preparation a separately monitored scalar flux leaves *every* sharp material record invariant. Removing the intermediate sector measurements, including the physical dephasing, restores the predicted interference fringe. The usual sharp records therefore identify a transported material number and a change of orbital orientation. They do not identify its electromagnetic charge character. [Original-start counts](counts.json.gz) · [Finite implication and counterexamples](PROOF.md)

| Native comparison | First lab | Second lab |
| --- | ---: | ---: |
| Five two-step backtracks versus parked, range of negative SWAP fractions on return | 2.970–13.581% | 2.969–13.581% |
| Ten face-pair order exchanges, negative / both copies returned | 70,237 / 656,020 | 69,521 / 652,782 |
| Ten identical route-order controls, negative / both copies returned | 0 / 655,601 | 0 / 654,661 |
| Range across individual exchanged face pairs | 3.449–17.672% | 3.446–17.534% |

Each arm began with **2⁴⁰ independent simulated copy pairs per lab**, including all failures. The count file lists the first failed sign and endpoint at each physical contact. On a continuing contact the mixed pair returned a negative SWAP sign and delivered the mark at the far endpoint. Its probability is 1/4. A six-contact route in each of two copies therefore succeeds with probability 4⁻¹². The surviving stocks, including the reference stock, are produced by the actual directed seam bookings in the two observers' record histories. No inverse turn is programmed for the return. Genuine gauge parallel transport along the reverse edge would undo the forward transport. These total native turns measurably fail that test even before comparing different faces. [Acquisition](measure.py) · [Pre-count design](DESIGN.md)

## An independently observed flux on the same marked preparation

On face (3, 2, 6), the source is the archived marked orbital at 3 with two independently re-prepared copies of the clear orbital from 2. The matched clear backgrounds make the interference test exactly soluble. The remaining nine ports are spectators. A separate balanced two-rail standard traverses the same scalar links and reads both phase quadratures. Its Y output at +π/2 counted 524,288 positives out of 524,288 at *both* stations. On reversal it counted zero at both. The source's own output is the joint event “three positive signs and the mark back at 3”, with 524,288 original starts per setting.

| Original-start return, exact | 0 flux | π flux | 2π flux |
| --- | ---: | ---: | ---: |
| Sharp sector reads, every candidate charge | 5/64 | 5/64 | 5/64 |
| Delayed sectors, q = 0 | 9/64 | 9/64 | 9/64 |
| Delayed sectors, q = +1 or −1 | 9/64 | 1/64 | 9/64 |
| Delayed sectors, q = 1/2 on a double cover | 9/64 | 5/64 | 1/64 |
| Delayed sectors, q = 2 | 9/64 | 9/64 | 9/64 |

The q = 2 fringe reaches 1/64 at π/2. The two laboratories' simultaneous intervals for the unit-character decrease from 0 to π were [0.11745, 0.13360] and [0.11717, 0.13333] with delayed sector measurement. Their sharp intervals were [−0.00947, 0.00668] and [−0.00839, 0.00776]. The delayed half-character decrease from 0 to 2π was [0.11642, 0.13258] and [0.11683, 0.13299]. The fringe is even under reversal of the material charge. The independent Y standard resolves the sign of the *applied flux*. It supplies no material charge sign. All charges, all 17 fluxes, three link wirings, modes, terminal locations and early failures are retained. [Both stations' results](results.json)

## What this establishes for OW-01

The earlier native herald selects one additive material mark, and separately calibrated electrical work measures that unit and excludes two stationary half-units of that coupled material. The new experiment follows the very sphere donor previously measured with a clear neighbor, and measures its actual closed transport. Assigning the same mark zero, half, one or double the reference material's scalar coupling leaves the sharp material and independent rail histories identical. Counting a half in a delayed instrumental completion demonstrates that the preparation can physically respond when the alternative is enabled. It supplies no half-charged *native* daughter. A second completion can keep a known reference material at weight two on a double cover and the sphere material at weight one. Existing one-reference calibrations cannot exclude this possibility on these histories. Gauge closure would require independent source or daughter records fixing the electromagnetic character and the primitive or faithful normalization, or a theorem tying those records to the model's actual matter. **OW-01 remains Partial for the effective electromagnetic electron.** [Earlier conserved current](../conserved_transport/README.md) · [Same marked donor](../../row_06/charged_singleton/README.md) · [Finite gauge premises](PROOF.md) · [OpenWave criterion and pin](../submission/CLAUSES.md)

These are simulated finite numbers, conditional on the archived preparation and specified instruments. The full six-level, three-stock check reconstructs both signs and every terminal location. The intervals use a simultaneous 99% Hoeffding bound for the two new laboratories. This coverage applies to their counts, not to the physical identity of the preparation, a prior calibration, or a continuum limit. The native service is the retained-cross comparison with single public AA, BB and AB signs. The aggregate contrast protocol in the general law specification has a different positive-branch booking. [Protocol details](PROOF.md) · [Law specification](../../../SPEC.md)

Run from the RER root. The first command needs only Python 3.11 or later. The producer is read-only by default. Its optional `--write` switch regenerates this study's two released data files.

~~~sh
python3 -I -B model/candidate_laws/mamenas_visser/openwave/row_01/gauge_flux/headline.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01.gauge_flux.measure
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_01/gauge_flux
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_01/gauge_flux/SharpFlux.lean)
LC_ALL=C shasum -a 256 -c model/candidate_laws/mamenas_visser/openwave/row_01/gauge_flux/SOURCE_FILES.sha256
(cd model/candidate_laws/mamenas_visser/openwave/row_01/gauge_flux && LC_ALL=C shasum -a 256 -c MANIFEST.sha256)
~~~
