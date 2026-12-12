# Independent review of the sharp breakup comparison

**Pass on the specified field-work comparison. OW-13 remains Partial locally, expected ⚠️.** The [criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion) asks whether the identified three-quark composites are stable. The new result decides connectivity of nine labelled stocks after their charges are disclosed, on the stated intervention and budget. It neither establishes unrestricted binding nor measures a spontaneous breakup rate.

Reviewed 12 December 2026. [Source and scope](README.md) · [Proof](PROOF.md) · [Receipt](receipt.json) · [Control tests](test_breakup.py). The receipt SHA-256 is `1c67c57f39b674a50b31d582c60963d7085cdfa6ceb5604110f71f4a735fc6a8`. I reran the mounted Level 1 replay and all five offline tests. They reproduce the receipt for release `20261203-electric-seams-v1`, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

## What was checked independently

Owners at the [two launch footprints](../uniform_release/readings.json) compare outward charge sums, bookings and occupancy records. The probe is at 7 for the neutral nine and 9 for the positive nine. A continuing field comparison preserves the free field work between bookings. The allowed maximum is the work of that same sharp launch plus 10⁻⁶, chosen after the preliminary results. No other record funds its moves.

I recomputed the equal-charge cases without the producer's path search. Delete all links with unequal endpoint readings. In the pinned case also delete every link to the probe. Within each remaining component, adjacent transpositions generate every permutation. Thus every possible support of the original nine is obtained by choosing exactly the initial number of core members in each component. Check connectivity on the **original** enrolled graph for every resulting support, removing the probe from the nine. This gives exactly the same set of zero-current exits, branch by branch. Ordinary occupancy alone would lose an important distinction here. The material record tells an upper from a vacant site even when their charge is identical.

| Original nine | Probe | Equal-charge exits | Further certified exits | Protected at this budget |
| --- | --- | ---: | ---: | ---: |
| Neutral | Pinned | 54 | 16 | 11 |
| Neutral | Mobile | 63 | 12 | 6 |
| Positive | Pinned | 78 | 3 | 0 |
| Positive | Mobile | 78 | 3 | 0 |

I checked the remaining classifications against the signed exchange cost, the arbitrary-wait bound and the [explicit delayed path](waiting.py). The offline tests independently reconstruct the enrolled graph and face order, propagate each successful path including the four waits on neutral record 69, and compare the final stock addresses and work after each intervention. Except on record 47, a blocked record has no equal-charge exit and each possible first unequal-charge move exceeds the budget. Costs on simultaneous disjoint links add. A short failed search would not suffice to exclude all waits.

## The recurrent branch

On neutral record 47 only the first 9–37 swap can reduce the work among charge-changing moves. The equal-charge alternatives cannot move the isolated upper to an empty site in either charge pattern. The [cycle bound](cycle.py) estimates the effects of that first swap with all 26 nonzero spectral projectors of the area-weighted field step. The residual and separation inequalities justify the outward allowances on those projectors. Free evolution preserves the norm used to bound deviations of the conjugate electric reading.

I requested a stronger numerical guard for repeated visits. A return to the original charge pattern may have shed some of the residual work present at launch. Its maximum remaining allowance relative to the gradient floor is 10⁻⁶ + r²/18, below 1.170 × 10⁻⁶. The conservative radius 1/200 allows 1/720000, about 1.389 × 10⁻⁶. I recomputed the following lower bounds directly from the exact fractions in the receipt.

* The first swap together with the cheapest different initial move exceeds 0.01983312.
* The first swap followed by a nonreturn move, at any wait, exceeds 0.00109151.
* If the inverse is accompanied by a disjoint move, the inverse alone restores at least the original gradient floor. Every extra move costs more than 1/720000.

Both combined bounds exceed the stronger allowance. The isolated inverse restores the initial divergence and hence the same radius bound. This closes the recurrence for any number of visits, including arbitrary waits. The stronger check changes no count or stored price.

## What remains distinguishable

The six unit links on two disjoint negative stars attain the exact static minimum 1/3. The two divergence constraints prove the matching lower bound. Connected and disconnected endpoints both attain it on this inventory. A low final work does not imply an accessible low-peak path from the particular preparation.

Requiring all three triples to be separately connected and their local weak positions uniformly distributed still permits fully separated examples at 0.579353726 and 0.523686419. These are extrema for charge statistics. They do not certify the required interference of the final triples. The existing [retained-contrast comparison](../contrast_floor/AUDIT.md) is consistent with all these results. It applies to a different, more selective experimental question. Disclosing the nine charges removes the 648 exchange contrasts while preserving the individual charge statistics. Quiet matter services also preserve disconnected controls.

The physical comparison still needs independently identified constituents and a common account of the released target and all relevant fragments. Costs of control, records, injected work and other channels are outside this field ledger. The [maintainers' answer](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) permits the observer route while retaining those outcome requirements. No filing or repin follows.

## Replay

From RER with the release mounted at the [documented location](../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.unconditional_breakup
python3 -B -m "$m.measure"
python3 -B -m unittest "$m.test_breakup"
~~~
