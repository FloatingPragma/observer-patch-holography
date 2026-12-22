# Can the gauge-boson candidates carry a source record?

Two simulated laboratories could distinguish all eleven source comparisons after two accepted clock ticks. At receivers two seams away their records gave zero source contrast in the native law, both in a uniform collar and in a collar with the opposite sector label. A control that sometimes exchanged the two ends of each addressed seam delivered a readable signal for every comparison on the same bookings. The measurements cover the two photon polarizations, the internal tags proposed for W⁺, W⁻ and Z, and each of the eight prepared gluon modes. [Detector and booking records](results.json) · [Definitions of the candidate preparations](../../mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md)

| Candidate and source comparison | Native two-hop difference across both labs and collars | Same bookings with half-exchange | Computed control difference |
| --- | ---: | ---: | ---: |
| Photon circular signs, W⁺/W⁻ directed tags, Z axial/transverse tags | −0.003064 to 0.000958 | 0.247962 to 0.252232 | 1/4 |
| Each gluon mode g1 through g8 versus its phase-erased source | −0.000988 to 0.000899 | 0.029246 to 0.032707 | 1/32 |

The single-port entries are differences in matched-analyzer click probability. The two-port entries are differences in mode fidelity reconstructed from local three-outcome measurements. Each reported range encloses the empirical differences across the indicated releases, rounded outwards. Each terminal measurement setting used 262,144 trials. The individual uncertainty intervals are in the records. Across all receivers, sources and effort measurements they have at least 99% simultaneous coverage.

## Sources, clock and detectors

The laboratories used separate stocks, independent detector draws and separate Interval Echo publication histories. Each accepted tick booked six collar contacts and a forward contact on each of two paths, (0, 5, 4) and (1, 8, 3). The first receiver appointment was after one hop and the second after two. The six path ports use the first triplet. The remaining ports supply uniform triplets in sector zero or one. The experimental inputs include the paths, source frames, repeated preparations and clock listener. [Native seam](../../../candidate_laws/mamenas_visser/candidate.py) · [Accepted tick protocol](../../mamenas_visser/CLOCK_FIELD.md)

The photon test launches opposite circular polarizations. The W comparison launches the two opposite tags after the calibrated native x/y transition service. The Z probe compares the axial tag with a transverse tag in the same sector. These three comparisons read internal mode labels. For each colour test, one source prepares the normalized Gell-Mann pair and the other dephases this same pair in the coordinate basis. Both have the same one-port marginals. At the source their overlap with the addressed mode is respectively one and one half. Each lab reconstructs this quantity from sixteen pairs of local analyzer settings with the existing dual frame. Public bookings determine the comparison frames at all three stations. [Colour identity](../../mamenas_visser_defect_catalogue/particle_search/ColourReadout.lean) · [Source and control execution](__main__.py)

At each scheduled contact, the observer makes 131,072 independent comparisons in each of the AA, BB and AB SWAP banks on native booking stocks. Both label alternatives induce the same three distributions. For colour, their one-port marginal matrices agree. For the single-port alternatives the source is pure and its booked partner is always uniform within a sharp sector. Native rotations preserve those facts throughout the release. Coupling the native booking draws therefore gives two valid experiments with exactly the same public transcript. The control reuses the measured bookings and changes each transport-seam instrument to a half-probability endpoint exchange after its native service. The collar contacts keep the native law.

## What repair effort measures

Define the booked burden per accepted tick as the sum of the published squared mismatches over the 16 contacts, divided by two. For source-minus-blank comparisons each lab also retains the *unclipped* three-bank estimates from an independent source-off run in the same material. This avoids a positive sampling bias when the true mismatch is zero.

| Sources | Measured source-minus-blank mismatch per tick | Finite expectation |
| --- | ---: | ---: |
| Photon, W and Z tag preparations | 0.98468 to 1.02099 | 1 |
| Each colour preparation | 0.47167 to 0.53490 | 1/2 |

For each source contact the exact excess over blank is its local purity minus 1/3. The overlap with a uniform neighbor in the same triplet is 1/3 for both the source and its blank. An opposite-sector neighbor has zero overlap with both. Each source port takes part in three contacts over two ticks. A pure single-port tag contributes 2/3 per contact. Each member of every prepared colour pair has purity 1/2 and contributes 1/6 per contact. This gives the table and holds for each of its paired alternatives.

The gross booked burden in the single-port runs was 1.00934–1.02767 per tick in the uniform collar and 4.99359–5.01957 in the opposite-sector collar. The underlying full native booking law is identical for these photon, W and Z source tags within either collar. All eight colour sources also share a booking law on this schedule. The two-hop exchange control gives different transport records with those same booked values. These readings measure the scheduled repair burden in squared-mismatch units. An energy interpretation would require a measured or proved map from that apparatus to an energy standard.

## Finite implication for a mass measurement

At fixed public settings the native channel factors over ports. The adjoint of a trace-preserving channel fixes the identity, so a receiver effect retains its original port support at every service. The two preparations in each comparison have identical initial marginals on the disjoint receiver. Their native receiver probabilities therefore agree on every common history. The booking-history laws agree here as well, so averaging over histories preserves the equality. Other source changes can alter the public bookings and can thereby carry a classical message. [Fixed-history support and feedback scope](../../mamenas_visser/CLOCK_FIELD.md#releasing-a-mamenas-visser-defect-in-three-spatial-dimensions)

In the control a single tag reaches the second receiver after two successful exchange coins, with probability 1/4. A phase-erased colour pair has the same individual marginals as its coherent alternative, so their difference appears only when *both* tags arrive. That requires four successful coins, with probability 1/16. The initial fidelity difference of 1/2 gives a far detector contrast of 1/32. The weakest lower confidence bound on that positive control was 0.024538, across all eight modes and both labs and materials. The raw detector effects also reproduce the full registered 36-level endpoint exchange in the independent transfer check. [Execution checks](test_transfer.py)

For a positive contrast aligned with these calibrated templates, the largest two-hop native upper confidence bound was 0.007548 for a single tag and 0.005607 for a colour fidelity difference. In a model that delivers the ideal encoded record with some probability and otherwise a label-independent record, these bound the delivered fraction by 0.76% and 1.13%, respectively. The exact native bound for these sources is zero. A source-to-receiver response of zero supplies no dispersion intercept or pole mass. A local internal frequency can coexist with this result. A photon interpretation needs a transverse propagating signal coupled to electric current. The strong channel needs colour-singlet production or scattering sensitive to noncommuting colour currents. Identifying W and Z requires calibrated charged or neutral currents and a resonance on the same preparation.

The 220 terminal difference intervals use Hoeffding's inequality on the two independent banks. For product-basis tomography the squared range entering the bound is the sum over settings of the squared ranges of their reconstruction weights. The 44 effort intervals use the corresponding weighted bound for sixteen source and blank comparisons per release. Each group receives half the overall 1% error allowance. Count uncertainty is conditional on the stated sources, apparatus and frame calibration.

From the RER root, run

```sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.gauge_bosons --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/gauge_bosons/test_transfer.py
```
