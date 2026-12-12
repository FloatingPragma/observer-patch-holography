# Can radiation help a two-level supply beat five?

**With external levels 0 and 0.436, the exchange score of this positive split is at most 5 at every nonzero selection rate.** Even an arbitrarily retuned two-level supply gives at most 5.049. Beating seven on this placement requires at least 37 distinct positive energy gaps in the combined external equipment.

[Exact comparisons](supply.py) · [Receipt](supply.json) · [Independent tree calculation](test_supply.py) · [Earlier bounds](../work_record/energy_reference/README.md)

## The same observer comparison

On release 20261203-electric-seams-v1, Level 1, use the 81 signalled positive assignments at (6,20,7), (10,11,36), (37,39,78), with companion 9. At delivery the groups are (6,7,20), (10,11,36), (37,39,79), companion 9. Allow all 81 assignments of one weak holder per group and one lower among those three weak holders. This includes the 63 used by the [two-angle detector](../coherent_exit/overlap/common/attainable/README.md#what-the-detector-reads). On fresh copies compare the interference of idle and exchange at each angle, resolve the final words, and sum the lengths of the paired contrasts with unit weights.

Hold fixed the Level 1 chart, calibrated divergence, stock inventory and central magnetic component. Require exact conservation of the c4/c5 work plus **all** changing external energies up to delivery, with no interaction energy left at either endpoint. The specified comparison waits for 2,108 additional records of each participant. The bound is independent of that duration. The selection flag can read the placement or another energy-compatible report. Supply the separate terminal detector afterwards. Permit arbitrary radiation and correlations. These are conditions on alternatives, beyond the requirements of a booked exchange.

## Why the bound has no radiation correction

The [energy polynomial and sign-flip argument](PROOF.md#exact-separation) give rational independence of 1 and the 26 quantum energies. For an input i and output j let W be gradient work and Δ the energy released by the supply. Every supported transition requires

    Δ = Wⱼ − Wᵢ + Σₘ 2ωₘ (N′ₘ − Nₘ).

For a rational gap, every occupation is therefore unchanged. All W are integer multiples of 1/494876742554923642116. The denominator 250 of 0.436 = 109/250 does not divide this integer. The supply must keep its level and W must stay fixed. The support argument also holds for preservation of the total energy distribution of this launch. It requires no energy measurement.

The 81 × 81 exact comparisons leave 18 output assignments. They are exactly the [previously identified vacuum set](../work_record/energy_reference/receipt.json), now for every radiation sector. At 79 the weak holder is upper. In each of the other two groups the weak position has three choices, and either group can have the lower. Each output has five eligible exchange partners, two changes in each free position and one change of the lower group.

Let xᵢ be the square root of the selected probability of assignment i. The total contrast on one directed assignment edge is at most xᵢ xⱼ by Cauchy–Schwarz on all resolved colour and unread records. The two angles must use the same preparation and repeatable phases. Summing 2xᵢ xⱼ ≤ xᵢ² + xⱼ² over the undirected edges gives 5 Σ xᵢ². Normalization gives **5**, replacing the earlier 5.021078 and 5.044807 ceilings for this supply. Equal weights and perfect contrasts attain five in the graph bound. Attainment with the physical detector is open.

## Can the gap be tuned?

Even an irrational gap has at most one representation as a rational number plus an integer combination of the quantum energies. Subtract any two representations to see this. Thus either direction of a given gap adds at most one absolute gradient difference. Of the 6,391 distinct absolute differences, 1,288 add no new output and 5,103 add exactly one.

For each of the 63 possible extra outputs the calculation verifies Av ≤ 5.049 v in integer arithmetic on the enlarged adjacency A. Give the extra output weight 794. Give the original outputs weights 2000, 1826 or 1783 according to how many of their first two weak positions differ from the extra output. Applying 2xᵢ xⱼ ≤ xᵢ² vⱼ/vᵢ + xⱼ² vᵢ/vⱼ proves the ceiling. As a control, tuning the gap to the price of input 8 reaching output 8 admits an extra output adjacent to 6 and 7. Weights 5 on the original 18 and 2 on the new one give an ideal graph score 1145/227 above five. This tests the support argument alone.

For many external levels, the full graph changes one of four ternary choices at a time. Each three-choice adjacency has eigenvalue 2 on constants and −1 on the perpendicular space. Summing gives 8 on constants and at most 5 elsewhere. On s supported outputs a unit vector has squared constant projection at most s/81. Hence the score is at most 5 + s/27. Above seven needs at least 55 outputs, requiring 55 − 18 = 37 distinct positive gaps. This requires at least ten distinct external energy levels, or at least 38 if equally spaced, counting all energies available before or after delivery. These are necessary conditions only.

The earlier ceiling for a general supply bounded by 1.762 still uses its radiation allowance. The present comparison does not imply free motion, independence of fragments or a binding energy.

## Replay

The receipt pins the release, manifest, original detector, launch, previous ceiling and spectrum. The tests project integer tree currents off the face cycles and enumerate actual label transpositions. From the research root, omit the archive option for the bundled chart alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.radiation_exchange
.venv/bin/python -B -m "$m.supply" --archive
.venv/bin/python -B -m pytest -q --pyargs "$m.test_supply"
~~~
