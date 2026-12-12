# Can a local material price charge for losing a constituent?

**[Does losing the neutral member cost more than moving it?](../relocation_work/README.md)** After staging, use the same booked contacts in two orders. One ending restores the three groups. The other loses a member. Both cost zero extra field work. In six neutral cases a spare can replace a departing member and every identification passes. The positive preparation has no spare at fixed charge locations. A detector can pay 38 work units on learning the outcome. Reversing that payment preserves the group readings, so it cannot establish a breakup price.

**One booked swap can destroy all three-group assignments without changing any field-only reading.** This happens on half of the ordinary opening outcomes on each of [A, B and C](../isolated_groups/README.md). The colour correlations survive. In a second comparison even a different material price at each site or contact cannot make loss uniformly costlier than intact relocation. One comparison across **three contacts** resolves what all smaller material regions miss.

[Replay](measure.py) · [Outcomes and routes](result.json) · [Independent local distributions](test_loss.py)

## The one-contact loss

Use the complete Level 1 enrolment of observer 0, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart comes from the archive. This is an exploratory simulation with the layouts and charge results known. Keep both orders and all outcomes of the [two ordinary openings](../isolated_groups/README.md). The first is a→x and the second b→y. L means the lower remains at the original double. U means the upper remains. Each word LL, LU, UL, UU has probability 1/4. The second letter determines neutral or positive.

A pair checks its load and outward electric sum. If x has the upper, book the indicated exchange with a vacant neighbour. Otherwise retain a refusal and do nothing. The conditional operation can use classical reports. Its coherent version exchanging just the two upper-vacancy words is a supplied gate. Neither occurs in the released kernel.

| Layout | a→x | b→y | Book if upper | Intact after booking on LL, LU | Intact after refusal on UL, UU |
|---|---|---|---|---|---|
| A | 50→53 | 56→40 | 53→73 | No | Yes |
| B | 72→54 | 50→51 | 54→57 | No | Yes |
| C | 22→61 | 56→52 | 61→63 | No | Yes |

The accepting exchange has zero electric write. A lower on the same path would write three thirds. An upper and vacancy exchange places. Both before and after, all services face singles and vacancies, so the [native guard](../../../SPEC.md#material-repair-and-booked-measurements) is quiet. The free field evolution is identical at matched counts, including any radiation already present. This is exact conservation of the specified field work on each branch. Removing the booking leaves the original configuration intact. A free instability has not been observed.

After the exchange no assignment of the ten holders gives three disjoint connected triples of two colours and one weak member at the original charge class. Try all pairings. Both charge classes lose identification with probability 1/2 under this intervention. With the [three equal coherent symmetric emissions and uniformly randomized wiring](../colour_selection/README.md), three odd selectors pass on 2/135 attempts. Of all attempts 1/135 pass and lose identification, 1/135 pass and remain intact, and 133/135 fail selection. The six colour holders are untouched. On fresh copies repeat the [calibrated colour comparisons](../colour_selection/collisions/CALIBRATION.md) before and after. All four expected collision counts vanish. Flipping the sign on missing colour zero of the first odd pair gives 0, 8/9, 8/9, 8/9. A chart or odd-sector pilot failure invalidates that interpretation. Occupancy reports remain necessary.

## Matched intact and dissolved controls

For each layout and charge class keep the same six colour holders, both lower locations and the released field on every branch. Compare two placements of the two upper stocks on fresh copies. The first upper destination in each column applies to the first L, the second to the first U. Reverse just the **destination** column for the loss experiment.

| Layout | Class | Destination for intact relocation | Other upper in both comparisons | Two sites that resolve loss |
|---|---|---|---|---|
| A | Neutral | 57, 69 | 40, 40 | 50 and 69 |
| A | Positive | 57, 69 | 56, 56 | 50 and 69 |
| B | Neutral | 48, 36 | 49, 49 | 54 and 48 |
| B | Positive | 34, 33 | 54, 50 | 50 and 34 |
| C | Neutral | 59, 77 | 52, 52 | 22 and 59 |
| C | Positive | 59, 77 | 56, 56 | 22 and 59 |

These are supplied endpoint comparisons. Within each fixed charge sector exchange displaced uppers with vacancies while leaving every colour and the entire field untouched. The inverse completes a unitary on that sector. Some endpoints require a wider gate. No sequence of individually isolated nearest-neighbour bookings is assumed. The intact operation changes a weak member's location while preserving its triple readings. It does not translate the whole nine rigidly. Each intact placement has one valid assignment. Each loss placement has none, even after regrouping. By comparison the [equal-price split on C LL](../isolated_groups/README.md#why-the-charged-holders-cannot-move-on-a-and-b) has one assignment with **two** connected components, verified at the same stationary price with the companion at 0.

**Why all smaller material regions tie.** Hide the first letter and preparation records. Average the two first-letter outcomes at their actual equal weights separately for each charge class. Use sharp branches or unread orthogonal opening records with the same colour factor. Away from the two destinations the material labels vary with the first letter only at the sites listed in `changed`. Every such site is at least three enrolled contacts from either destination. Any named set of diameter at most two misses one of these sets. If it misses the destinations the two alternatives agree branch by branch. If it misses the other changed sites, interchanging the equally weighted first letters makes them agree. The common signed colour preparation factors out even when only part of it is accessible. Thus the entire reduced material density operator agrees on the named set. The independent test checks every maximal such set by finding the cliques of the squared contact graph.

The optimal success probability for equal priors on one such local read is 1/2. For any additive material observable made of terms each supported on one such set, the mean is identical. Terms may be site-specific, many-body and mutually noncommuting. In particular the differences of loss minus intact energy on the two first-letter outcomes **sum to zero**. At least one is nonpositive. This rules out a strictly positive mean premium on both outcomes from any such fixed material Hamiltonian. An equal field contribution at fixed charge cannot help. This comparison leaves room for a price on **every** relocation away from the original launch or an intermediate cost on the route.

The last column attains perfect discrimination with two reports at distance three. On A check whether holder 50 is lower. If so, 69 must be vacant in the intact experiment. Otherwise 69 must be upper. The loss experiment reverses the answer. Each receipt's `intact_rule` maps the first holder's label (0 vacancy, 4 upper, 5 lower) to the expected upper destination. Error probability at most e on each label leaves success at least 1−2e by the union bound. Route length measures support. The holders compare reports afterwards on their own records.

This equality concerns material in one small region without side information. It does not cover joining reports from different regions, measuring the full distribution of a sum or adding couplings to the field, collar or journal. Those can expose the first letter. The equality also does not imply equality of spectra of arbitrary proposed material energies.

## What an extra clock could establish

A local price test on the **one-contact** loss uses fresh LL or LU copies. Compare a controlled booking and its inverse separated by n continuing counts against an idle arm with the same appointments. Match the active clock hardware on both arms and subtract its calibrated zero-wait phase. Keep the control coherent. On the fixed [c3–c6 construction](../../../SPEC.md#declared-construction) the write is zero and all intermediate services are quiet. The [field-clock formula](../isolated_groups/CLOCKS.md) gives signed means (1,0) for every n. The material hand measures booked exposure. It provides no independent free-work calibration for the upper.

For sensitivity inject a relative phase as if the loss had an extra stationary price δ in the same units. The sign pair becomes the real and imaginary parts of exp(−inδ/6). With δ = 1/18 the second sign at n = 108 is −0.84147. With δ = 12π both signs agree with the unperturbed ones at **every integer count**.

Let J count contacts joining an upper to a colour. Its value on each original or matched relocated endpoint is one for neutral, two for positive. The first one-contact loss reduces it by one. C's detached LL control retains one. The hypothetical prices 12πJ and 12π(constant − J) would give opposite first-loss increments and opposite contributions to the neutral excess. Both exponentiate to identity per count and commute with free field evolution. They are indistinguishable if inserted **only as full free-count phases between fixed instruments**. Neither is a measured source of work. The ambiguity need not hold with an independently calibrated continuous coupling, measured store debit or control on intermediate phases. No extra term is added to the candidate.

The two opposite stationary orderings on A and B remain. Neither a material breakup threshold nor an isolated mass order follows. A discriminating datum would be a work debit for the three-contact comparison on the same released records, with the booking cost and any site-dependent relocation cost separately accounted for.

Run from the research root. Omit `--mounted` for the deposited chart.

    p=model.candidate_laws.reciprocal_seam.openwave.row_13.material_loss
    .venv/bin/python -B -W error -m "$p.measure" --mounted
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$p.test_loss"
