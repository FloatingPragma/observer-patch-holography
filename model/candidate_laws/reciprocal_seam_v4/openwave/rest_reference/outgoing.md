# Does the pair keep its own frequency after the collision?

**Yes at the two tested speeds, relative to a uniform reference with the same inventory.** After the probe has crossed, observers recover the incoming packet's return angle to within .000005 radians per sweep in the simulation. [Leaving all three signals in flight](continued.md) gives a further test of how long the two closest on the left stay together. The frequency is relative. It cannot fix the energy of creating either stock.

[Readings](outgoing.json) · [Experiment](outgoing.py) · [Checks](test_outgoing.py) · [Incoming comparison](packet_clock.md) · [Collision calibration](passage.md)

## How to use ordinary position reports

Repeat the [Level 4 launches](passage.md#the-observers-and-their-clocks) on the same 200 holders, release `20261203-electric-seams-v1`. The receipt checks the manifest and digest of the collision record. The wiring and priorities come from the archive. All trials here are simulated follow-ups. Each holder counts continuing records from release, including waits. Stop separate copies after 390 or 395 aligned counts (78 or 79 sweeps). Apply the same alignment to the launch and receiver as before. Record just the three positions x < y < z on each complete copy. The rightmost position defines a detector, with no label tracking which input reached it.

Prepare a uniform reference u over the D = 1,313,400 triples, with coefficient 1/√D at every triple. Every registered exchange fixes u in the chosen convention. For a launch v use four coherent settings (u + αv)/√wα for α = 1, −1, i, −i. The squared normalizers wα are known at release and sum to eight. If a setting vanishes it contributes zero. For terminal triple b and setting frequency pα(b) form

    Jₜ(b) = √D/4 Σα conjugate(α) wα pα(b).

Expanding gives precisely the terminal coefficient relative to u, including its sign. Any common phase paid on the entire sector cancels. This requires calibrated coherent **preparations** and matched clocks. It requires no continuing observation of the moving positions. The calculation verifies the inversion at every triple and keeps the four weights per stop and the contractions below. The [replay](outgoing.py) regenerates the individual predicted rates.

The same method in the one-, two- and three-report sectors can evaluate the [passage fringe](passage.md) by summing the products of the three reconstructed arrays with the stated address ordering. This uses the uniform references as phase origins in each sector. An additional unknown phase between two different guide configurations would need calibration in a direct interferometer.

## Remove just the probe's motion

Embed Jₜ into a matrix mₜ(x,y;z), setting entries outside x < y < z to zero. Let U and V denote a calibrated sweep on an isolated pair and on a single. Let P keep z−y ≥ 10. Compute the following complex number from the two stops, using the usual inner product with the first argument conjugated.

    G = ⟨(I ⊗ V) P m₇₈, m₇₉⟩ = ⟨P m₇₈, (U ⊗ I) m₇₈⟩.

For the equality, after V the test vector has gap at least eight. Running one full three-report sweep backwards from that support changes the gap by at most four. The right report cannot touch the other two or change their order in those two alternating layers. The inverse therefore factors and cancels V. The projection occurs on one side only. The calculation checks the equality at gaps ten and eighteen. Without a guard the split trial misses the equality by about .00017 radians.

Here the price is **minus** the signed argument used for the [incoming packet](packet_clock.md). One sweep is five continuing counts.

| Launch | Probability of gap | Modulus of G | Price before | Price after |
|---|---:|---:|---:|---:|
| Pair, d = .58 | .999952 | .999949 | 1.85311266 | 1.85311201 |
| Pair, d = .86 | .999469 | .999461 | 1.85311266 | 1.85310770 |
| Split, d = .58 | .983688 | .981745 | −.00942040 | −.00934596 |

These figures compare whole packets. A pure stationary component has price 1.85459044. The three-stock return without subtracting the probe gives a different angle. No identity of a charged nine, stationarity of the whole launch or absolute energy follows from G.

For exact weights and absolute frequency errors at most ε per triple per setting the vector error is at most η = 2Dε. A two-vector comparison of norm-one inputs changes by at most 2η+η². At ε = 10⁻¹⁰ this is below .000526. That can distinguish the split and compact answers but cannot establish equality to five millionths. For the alternative three-sector passage comparison the error bound is the product of (1+2Dⱼε) for Dⱼ = 200, 19900, 1313400, minus one. At ε = 7 × 10⁻¹¹ this gives less than .000187 in the fringe, or .000094 per complementary port. These are demanding assumptions. No finite sample precision is claimed.

## What if the probe is removed?

This is a different follow-up. Record only the gap pass and store the rightmost address in an orthogonal register, without copying the other positions. Supply an isolated guide for the remaining pair with exactly the same 200 holders, contacts and conversion. In this apparatus the relevant vector is w = P m₇₈ on **both** sides. Write μ = ‖w‖², c for the total probability of passing with y−x ≤ 4, and R = ⟨w,(U ⊗ I)w⟩. The smallest norm difference from a phase times w is √(2μ−2|R|). Iterating the triangle inequality and bounding the amplitude outside the four-link window gives, per original attempt at each later stop k,

    Pr(pass and close at k) ≥ max(0, μ − [√(μ−c) + k√(2μ−2|R|)]²).

Through 40 further isolated sweeps the lower bounds are .95967 and .81489 for the compact launches in table order. The split bound is zero. Directly evolving the eight largest orthogonal components of the stored address gives at least .99837 and .99779 at 40, with less than .000086 omitted weight in either. Even adding the omitted weight, the split gives less than .00371. A unitary basis change on the stored address leaves the summed rates invariant.

For a more stable error budget, compute the bound on the reconstructed vector, then subtract 2η+η² once from the resulting probability. The projection and subsequent evolution do not amplify a vector error. The [uninterrupted test](continued.md) dispenses with this additional apparatus.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
LDC_ROOT=../large-defect-collider .venv/bin/python -B -W error -m "$m.outgoing" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_outgoing"
~~~

Omit `--mounted` and `LDC_ROOT` for the deposited chart and exchange.
