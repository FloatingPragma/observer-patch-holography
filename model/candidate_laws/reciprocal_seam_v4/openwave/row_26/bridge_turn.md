# Does another stationary reference rescue the two-visit price?

**No faithful stationary reference makes the three-holder entropy slope equal a positively weighted sum of the next two visit prices on all preparations.** Two opposite changes preserve the entire regional spectrum at launch and after the first visit. The second visit charges different prices. Every sharp location frequency agrees through both visits.

[Same guide and register](bridge_region.md) · [Simulated measurements](bridge_turn.json) · [Native propagation](bridge_turn.py) · [Exact matrix checks](test_bridge_turn.py)

## One comparison

Use the same isolated Level 4 guide 288, 291, 290, 481, 483, 480, numbered 0 through 5. Keep one neutral upper, five vacancies, zero electric readings, fixed exterior and both visit matchings. The [guide receipt](../rest_reference/field_blind.json) supplies the archive digests. These are prepared simulations. The regional register is the first three holders with the outside outcome retained as vacuum.

Let R be any full-rank mixture stationary under one sweep U = BA. Supply the two preparations R ± tD for sufficiently small positive t. For the local comparison D has only the following block on the first three holders, in placement order.

    d = [  0     1    −1−2i ]
        [  1     0       0  ]
        [−1+2i   0       0  ]

Use fresh copies for each question. Ask occupancy at counts 0, 1 and 2 including waits, and odd exchange signs immediately before the respective visits. The perturbation leaves all sharp location rates fixed through both visits. At A it leaves both paid signs fixed. At B only the 288–291 sign changes, by ±t. Including both settings, any strictly positive weight on that visit distinguishes the prices. Arbitrary fixed site prices at these stops add no difference.

For the [reference of the regional experiment](bridge_region.md#prepare-two-stationary-changes), R = (I + all-ones matrix)/12, set t = 1/72. All sites read 1/6. The 288–291 odd frequencies at the paid visit are 7/72 and 5/72. Their cost difference is π/72 radians per sweep. Measuring the same sign **before** A reverses that difference. Timing the question matters.

## Why changing R cannot remove the discrepancy

The factors A and B are symmetric unitaries. Hence AUA† = AB = Uᵀ. If Uv = λv then Uᵀ acts with eigenvalue λ on the complex conjugate of v. Since [the six eigenvalues are distinct](bridge_region.md#exact-verification), A sends each stationary ray to its conjugate up to phase. Thus ARA† is the conjugate of R.

Direct multiplication gives ADA† = −conjugate(D). Consequently A maps R+tD to the conjugate of R−tD. Visit A acts separately within the two halves. Reduction to the three holders therefore gives identical spectra for the two launches, also just before B. The entropy slope at zero vanishes. The location and sign statements follow from the same identity and the real 01 entry after A, which produces no change of population at B. This proves the obstruction for arbitrary variations at every such reference.

The variations themselves need not be stationary. In fact the two launches have **identical populations on every sweep frequency**, because conjugation after A preserves these populations. A conserved price diagonal on the sweep lines cannot distinguish them. This result tests a source built from the next two visits. The [stationary variation](bridge_region.md) tests the converse direction with changed entropy and unchanged exchange prices.

## A boundary control

At the specified R use two further pairs of preparations. Let V place three entries on 0,1,2 and W place them on 5,4,3. Keep the same R and t. Supply either perturbation

    reflected    (V+W) d (V+W)†
    separate     V d V† + W d W†.

Both have norm at most 2√6, so R ± tD is positive. The two designs have identical reduced registers on each half at launch and before B for each sign. Only the added coherence across the boundary differs. They also have identical **active** sign probabilities at A and B. Both 01 and 45 change by ±t at B. The 23 price stays fixed.

After the sweep, compare two independently prepared copies of the first three holders by the sign of swapping the two complete registers. The supplied coherent comparison includes vacuum and every occupied result. Its odd probability is half of one minus the regional purity.

| Perturbation | Before B, either sign | After B, plus | After B, minus |
|---|---:|---:|---:|
| Reflected | 269/864 | 269/864 | 269/864 |
| Separate | 269/864 | 3221/10368 | 3245/10368 |

The second contrast is 1/432 and survives absolute errors of .001 per frequency. Purity alone need not fix entropy. In the reflected case the perturbation has support only on reflection-even amplitudes. These have equal entries at 2 and 3, so the middle exchange acts trivially there. R commutes with every exchange. At every count the regional block thus evolves by internal unitaries and preserves its spectrum. The control removes only the added correlations, leaving the reference intact. It demonstrates why a regional prediction after a boundary contact needs more than the two incoming reduced registers and the paid rates.

These comparisons assume the named register and preparable variations. They do not identify a proper region, conserved gravitational source, controller contribution or fixed-volume area change. A claim for [gravity](../GRAVITY.md) requires those identifications on the same system.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.bridge_turn"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bridge_turn"
~~~
