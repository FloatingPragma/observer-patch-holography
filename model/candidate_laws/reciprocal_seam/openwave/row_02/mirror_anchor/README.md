# Can one observer weigh both signs on the very same five links?

**Yes for the raw electric energy.** Keeping the instruments and compensating charges in place, each charged arrangement costs ¼ above either neutral arrangement on the selected layout. Taking out the stem link leaves zero excess. This comparison isolates precisely which part of the energy has an experimentally checkable particle–hole symmetry.

[Calculation](measure.py) · [Independent incidence solve and routes](test_measure.py) · [Stock complement](../../row_08/NATIVE_CHANNEL.md) · [Why the split matters](../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L743)

## Fixed reference and instrument

Use the [two balanced fixtures](../dressed_charge/BALANCED_ARM.md) on Level 4 replicas, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal authenticates the two strict entrances per fixture. Keep the same eleven link closures, all spectator contacts and both stems at each root. In each five-site arm put three colours of one third each and two weak singles, upper U and lower L of charges zero and −3 thirds. The root holds U. Distribute two L among the four weak positions. The complete reference has one L on each arm. The two sign tests have LL on one arm, UU on the other, in both orders. A single root can therefore see either sign without changing total stock, spectator positions, or contact wiring between trials.

At 3569 the strict entrances are 3571–3568 and 3580–3574. On copies, move the far weak positions to 3444 and 3582 by full exchanges. The second root 3702 uses 3708–3678 and 3669–3677 after routing. Use the signed writes on every swap, then park the bookings. Every stock is single, so ordinary comparisons are quiet. The commissioned readings cover all six weak arrangements, including both charge signs produced by swapping across the root. Each stem reads minus the enclosed charge. Each branch is a tree so no face updates change any of these readings. The exterior is common. No pulse or loading costs enter the dwell. The receiver sums the five squared fluxes in thirds once per link, dividing by 36 for the [c4 energy](../../../SPEC.md#declared-construction).

## Same observer, same meter, both signs

Entries give 36 times the electric energy. These are exact replica calculations. The ordering of the two selected sites is from the nearer to the farther one.

| Geometry | UU (+e) | UL | LU | LL (−e) |
|---|---:|---:|---:|---:|
| First arm, original adjacent sites | 32 | 14 | 23 | 23 |
| Second arm, original adjacent sites | 23 | 23 | 14 | 32 |
| First arm, four edges apart | 23 | 14 | 14 | 23 |
| Second arm, two edges apart | 16 | 7 | 7 | 16 |

The last two rows are the only choices among ten pairs per arm with equal values on both complementary pairs. In the first arm every word costs 14 off the stem and in the second every word costs 7 there. A charged stem adds 9 in either direction. On the original placement the same apparatus separates the two signs by ¼. These comparisons use sharp placements and the field step alone. The original active exchange meter includes an additional term.

**Parity test.** On any rooted branch with integer sharp fields, changing UU to LL changes the reading on each edge by three times the number of switched sites downstream. Call that number m and the opening reading f. The change of the squared reading divided by three is 2fm + 3m². It is odd exactly where m is one, on the simple path between the two sites. Hence for odd distance the local energy changes by an odd multiple of 1/12. Two adjacent positions cannot realize the same electric cost for both signs in this class. An even distance allows a match but does not force one.

**Limit.** The identity concerns the measured electric term of the prepared apparatus. The conjugation of the exterior component labels in [Lean](../../../../../../Lean/Screen/ExteriorSelection.lean) does not assert equality of total local material energies. No receiving measurement here requires an extra material contribution to transform like this five-link meter. The two opposite signed changes share one closed preparation. They cannot serve as a test of two independently weighed copies of the negative single. Assigning the stem energy to a rest mass would count the route field again.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.mirror_anchor.measure
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/mirror_anchor
~~~
