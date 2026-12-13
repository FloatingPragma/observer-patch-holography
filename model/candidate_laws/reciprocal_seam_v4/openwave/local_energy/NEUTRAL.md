# Can a charge detector distinguish an occupied neutral site from a vacancy?

**Yes, given one known vacancy for comparison.** On the two [camera layouts](../../research/repair_geometry/contacts.json) an observer can ask whether a negative charge returns to the middle of a three-site detector. At detector count 37 the return probability is .097799 for a vacancy and .510542 for an occupied neutral site. If sharp terminal load is available, reading it together with charge answers the same question directly and needs no reference. A single charge return is probabilistic.

These are simulated terminal comparisons on the [registered v4 tree release](../../SPEC.md). The extra vacancy, routing, waits and comparisons belong to the apparatus. There is no change to the law.

## Why the internal comparison misses the difference

Use the two strict openings, three singles of colour 1, three of colour 3, two lowers and two neutral uppers U. Keep both companion possibilities coherent with their strict signs and no class mark. The ten owners have zero exterior displacement in this follow-up. Park the face action. All ten sites are occupied in this source. Its two sites of charge zero must be U *given the preparation*. To test whether an instrument can establish this independently, use controls with the same charge amplitudes and replace the two U by two vacancies V or the symmetric combination (UV + VU)/√2. Only UU is the original strict release.

For any configuration of charged names, put the same normalized symmetric neutral combination on its two remaining sites. For each fixed number of U this is an isometry since different configurations have disjoint supports. A transposition takes this sum to the corresponding sum on the permuted sites. Its electric write depends only on charge. Hence every exchange intertwines the three isometries, as do charge projectors and operations on a common field. Sums, products and exponentials retain the identity. By induction on the recorded outcomes even adaptive sequences of such operations have the same probabilities in the three preparations. The proof allows a field that responds to these charge writes. The numerical meter below uses the isolated tree only.

The [calculation](neutral.py) checks the lifts, all nine swaps and their fluxes for every one of 25,200 original words on each layout. Here the symmetric sector has weight one. The [earlier path example](../../research/repair_geometry/SIGNALS.md#which-sign-survives-every-rearrangement) with two extra vacancies had weight 1/6.

This exclusion assumes no additional neutral sample and no operation sensitive to the neutral name except by permutation. In particular, the zero-reference result leaves sharp load, port response and nonsymmetric inputs open. The antisymmetric UV control already gives .923285 return using just the internal pair. Copying which neutral sits where would spoil the even UV control.

## A terminal comparison

Use fresh copies at each free wait. Resolve the terminal charge pattern, preserving coherence between the equal-charge names. Select either of the two neutral sites with equal probability. Log its address. Take the first lower in layout index order. Bring that lower to 6, the selected neutral to 8 and a fresh vacancy to 7. For the internal control use the other neutral in place of the fresh vacancy. This is terminal staging by booked full swaps with their flux writes, no intermediate name records and no relative phases from waiting. An endpoint transposition follows the path forward, then retraces all but the last edge. On each layout all 1,260 charge placements, both choices and both arms reach the required ports in at most 43 swaps, with zero flux at both neutral leaves.

Hold all other contacts fixed. Start the separate detector count with 6–8, then 7–6, repeating in priority order 2, 14. The three owners 7, 6, 8 are 1553065112, 1553065136, 1553065139. Observer 1553065136 records whether its charge is again −3 thirds. The [exchange-sign detector](../../research/repair_geometry/SIGNALS.md#what-the-lower-detects) has return effect

    R = p_even (I + S)/2 + p_odd (I − S)/2

where S exchanges the neutral ends. Both rates agree through detector count two. At 37 they differ by .825486. With a fresh V in product with the selected input, the expectation of S is that input's vacancy probability, even if it is entangled with other owners. Thus for occupied probability u the return rate is

    p = b + (a − b) u
    b = p_even = .097798909
    a = (p_even + p_odd)/2 = .510541731.

For uncertainties of at most ε each on p, a and b, the inferred u differs by at most 2ε divided by the absolute measured contrast, when nonzero. This calibration assumes the fresh vacancy, the specified fields and the order of visits. A stray field or an unknown reference requires a new calibration.

| U count in ten | Internal pair return | Return with fresh V | Total sharp load |
|---|---:|---:|---:|
| 0 | .097799 | .097799 | 8 |
| 1, even order | .097799 | .304170 | 9 |
| 2, strict source | .097799 | .510542 | 10 |

Uniform selection gives mean u equal to half the U count at every free wait, independent of how the uppers rearrange. The two adjacent predicted rates differ by .206371. One reference is minimal for separating these three controls within the specified charge and exchange operations. The direct load comparison lies outside that restriction.

## Where do the returns come from?

Let Pᵢ be the probability of choosing site i and Jᵢ the probability of choosing it **and** seeing a return. All trials count. The probability that site i is occupied and neutral before staging is 2(Jᵢ − b Pᵢ)/(a − b). The factor two undoes random selection. On separate copies the observers read sharp load and charge at each terminal site. Both methods agree within 2 × 10⁻¹² at every recorded wait. For the strict source, the first companion reading .473490 at count one also agrees with the [unmarked comparison](../../research/observer_clock/CHANGE.md).

Use the original nine-site centre 1553016904. The [records](neutral.json) include the mean U count within each radius of zero to three enrolled hops and retain selections of the tenth site. The two layouts overlap.

| Free count, strict source | Centre I | Centre II | Nine I | Nine II |
|---|---:|---:|---:|---:|
| 0 | 0 | 0 | 1.500000 | 1.500000 |
| 16 | .159659 | .316004 | 1.840945 | 1.863342 |
| 37 | .267798 | .215443 | 1.832593 | 1.858307 |

The profile concerns neutral occupancy at fixed addresses. The total comes from a conserved inventory. Neither reading establishes a bound moving group, an energy cost for removing a member or a rest mass difference. Constant offsets per stock still give common phases in these fixed inventories. No OpenWave grade changes.

## Provenance and replay

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [camera](../../research/repair_geometry/geometry.py) checks both layouts around footprints 79044659050731 and 79044659195276. The [reciprocal contact receipt](../joint_field/protected.py) checks owner 1553016908 beside 1553016911 at priority 21. Only this extra edge is staged, with a supplied blank on the new site. The archive verifies the wiring. It does not report this preparation or the simulated returns.

From RER, omit `--mounted` to replay the deposited contacts. The [tests](test_neutral.py) also propagate both neutral orders together to check the off-diagonal return effect.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.neutral --mounted
    .venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/test_neutral.py
