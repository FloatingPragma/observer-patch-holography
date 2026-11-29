# Identifying the products of a measured decay

The full source-to-product map test preserves the coherent step, losses and complete original record laws under all four particle completions. The largest numerical residual is below 2×10⁻¹². A heavy product and a charged pair remain admissible under that stronger comparison. [Explicit same-source maps](../../row_09/product_intertwiner/README.md) · [Held local review packet](../../../../../../openwave/mamenas_visser/row_09/README.md)

The conserving middle-tag source reaches exactly one emitted daughter-mode channel at each of the two sphere preparations. Both simulated stations' fine-mode counts agree exactly with their inclusive daughter counts, including refusals after emission. The independently read neutral clock agrees with the charged parent-minus-daughter beat. This establishes source-dependent release of a positive-energy product on that supplied apparatus. It does not identify the individual product's charge, mass or multiplicity. [Protocol](PROTOCOL.md) · [Source-bound results](results.json) · [Finite product and mass implications](ProductRecords.lean)

| Preparation | Mode energy in chart units, computed | Inclusive emissions at 192, stations A / B | Refused after emission, A / B |
| --- | ---: | ---: | ---: |
| L12 | 0.040164480355 | 212,430 / 212,323 | 30 / 23 |
| L13 | 0.040189943174 | 212,738 / 212,360 | 28 / 44 |

Each station has 1,048,576 original starts per stop. The L13 measured energy intervals, intersected under the conserving-source implication, are [0.04018953481, 0.04019044294] and [0.04018948486, 0.04019039299]. Every regenerated yield lies in the archived-count interval. The calculation rebuilds the passive matrix from the enrolled source words and analyzes the stored simulated draws. It introduces no fresh acquisition or independent confirmation of the source code.

## Which particle facts follow?

For any measured energy E, four explicitly checked completions give the same total energy E, zero total momentum and zero total charge: one neutral particle at rest with mass E, two massless neutral particles, two neutral particles of mass E/4, or an oppositely charged pair with masses E/4. Their individual momenta and particle counts differ. Orthogonal mode labels and the source operations can be carried to each completion by an isometry, leaving the original energy and daughter readers unchanged. These are counterexamples to inferring particle identity from those records. They make no claim of native formation of the alternative particles.

Consequently even an additional total-charge-zero measurement would not establish neutral constituents. The emitted energy is about 99.52% of the middle line, so a bound m ≤ E from positive-energy kinematics supplies no light-mass identification. The names of the reservoir basis and its modes provide no individual-current assay. A separate flight or endpoint mass does not attach to this source without a measured or proved same-product map.

The [finite mass bound](ProductRecords.lean) propagates independent energy and momentum intervals through an established same-product mass shell. A finite theorem could instead force the same charge and mass conclusions from a measurable precursor. Either route can close OW-09 without direct sensitivity to the final tiny mass. Here source-dependent emission and positive energy are established on the conserving apparatus; the implication to individual light, charge-zero products needs its measured antecedent. The same multiplicity distinction applies to the two weak neutral products of OW-24. A single reservoir mode can encode one or several particles, so its count proves neither choice. [Cold-source theorem and lifetime test](../../row_24/README.md)

From the RER root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.decay_products --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/observer_metrology/decay_products
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/decay_products/ProductRecords.lean)
```
