# Why the first two contacts break the original three-group reading

13 December 2026 · [Clock and range](README.md) · [Preparation](../repair_geometry/SIGNALS.md) · [Plan](PLAN.md) · [Field action](ACTION.md)

**On both tested layouts, at most 37.7% of launches keep the initial charge of the nine and admit three connected triples after two counts.** This holds for arbitrary colour names, relative phases and mixtures on the specified inputs. The calculation explains two different losses. A weak member can trade places with the external partner. Another can leave its triple short of a weak member. A change of coordinates or a search over alternative assignments cannot remove either loss here.

These are fresh simulated releases on the same two overlapping ten-holder camera layouts. The [archived contacts](../repair_geometry/contacts.json) give the ordered keys. Use the original two strict writes, fixed exterior with zero displacement, six colour singles, two neutral uppers U and two negative lowers L. Denote the upper-companion preparation by N and the lower-companion preparation by P. Resolve that class initially. Each occurs with probability 1/2 on the strict source. These names describe charges. Identification with neutron and proton is open.

## Find the groups from the records

Reconstruct the tree by joining pairs with [measured range one](echo.json). Check all other ranges by shortest paths. On each terminal reading allow **any** weak companion with the given class, leaving a connected nine. Partition those nine into three connected triples, each with one weak label and two colours. Keep every possibility. This is a necessary charge and occupancy test for this assignment. In particular the actual seeded colours have zero support on the earlier six-colour singlet.

A companion must be a leaf. In the remaining tree an edge cut separating groups must leave a multiple of three sites on both sides. An edge internal to a connected triple would put either one or two of its members on one side in addition to complete triples. Thus the divisible cuts are forced and the partition, if possible, is unique given the companion. The [reader](groups.py) and [enumeration of all two-edge cuts](test_observers.py) agree. In the zero-based order of the receipt, layout I permits sites 5, 7, 8, 9 and II permits 2, 9. For any choice except 9, the partition contains {0,1,9}.

A charge measurement on the two internal cuts is also a separation control. Take the side away from the companion. Its charge in thirds is either one triple's −1 or 2, or the sum of two, −2, 1 or 4. Thus the squared flux is at least one. An extra empty link at unchanged partition, order and boundary costs at least 1/108 in the [electric generator](../contact_price/SPLIT.md). This bound holds on the identified outcomes. Rearrangement can invalidate the partition. The transfer cost alone gives no free breakup threshold.

## An upper bound independent of the internal signs

Number the triples 012, 345, 678. Start with opposite weak members at 0 and 9, and at 3 and 6. Let q be the charge at 6 in thirds. The charge at 3 is −3−q. All other sites have charge +1. With a sharp initial companion, all internal colour assignments and both orders of 3 and 6 are allowed coherently. Each of the following statements is on the first two **matched counts** after release.

* At count one both layouts exchange on 0–9 and 6–8. The additional 4–5 contact on I is internal to two colours. Count two uses 0–1 and 3–6. Thus {0,1,9} always contains two weak members and no alternative companion assignment can pass.
* On 0–9 the companion changes the class with probability T(9). Here T(z) is the [single-contact transfer](../../SPEC.md#the-local-comparison) for a change z of squared electric reading. That contact is over before 0–1 acts. The latter conserves the weak count of 012.
* On 6–8 the outward reading on the leaf link changes from −1 to −q on transfer, hence z = q²−1. If there was no transfer, the following 3–6 contact exchanges two weak labels, preserving both groups. After transfer the next contact exchanges a weak member at 3 with a colour at 6. The component beyond that cut initially has charge 2+q. Its new charge on transfer is −2. The second change in squared reading is 4−(2+q)².
* Failure therefore requires both successive transfers. The failed records retain the original q at 8, so the two possible q branches have orthogonal failures. For a fixed q the failures are injective permutations of the input colour words with a common modulus, up to independent unitary changes of the other colours. The 0–9 class comparison acts on a separate pair with fixed combined charge. The three transfer gaps depend only on the indicated local charges. Idle link phases are diagonal, and crossing a different link leaves each of these fluxes unchanged. The norm argument needs no statistical independence assumption on the colour preparation.

The pass probability is a convex combination over q of

    [1 − T(9)] [1 − T(q²−1) T(4−(2+q)²)].

Here T(z) = g² sin²(w)/w², g = π/4, w² = g²+(z/216)². Each |z| ≤ 9. Hence π/4 ≤ w < π/2, sin²(w) ≥ 1/2, g² ≥ 9/16 and (z/216)² ≤ 1/576. This gives T ≥ 162/325 and the product above is strictly below .377. [Lean](Records.lean) checks the inequality and convex step with these premises. The identification of the branches and the trigonometric interval are the argument above.

| Charge at 6 | Chance of losing the second grouping | Same class and all three groups |
|---|---:|---:|
| 0 | .24999814 | .37522738 |
| −3 | .24986395 | .37529451 |

[Using the Level 1 price calibration](early.json) gives .50030192 for retention of the original charge alone and .37526094 for the equal-weight launch with all three groups. Dropping the original class requirement gives about .75007 for the three groups with either class. The [independent matrix audit](audit_gram.py) builds the local exponentials, enumerates the partitions and tests all 5,832 input columns across two layouts, two companion classes, two weak orders and 3⁶ colour assignments. The largest absolute off-diagonal column sum of the accepted Gram matrices is below 10⁻¹⁵. This numerical check supports the analytical bound.

**A different reading survives the first contact.** Leave the first companion unresolved and compare the two coherent alternatives by their whole-exchange sign, including the flux. The strict minus combination gives odd probability .998594 after one count. Copying the initial class gives .5. This [separate measurement](early.py) cannot be combined with a claim that one definite initial class was retained. The [one-bit comparison](CHANGE.md) can instead detect a change without naming the initial class. It preserves the odd probability on this preparation and changes the final class frequencies. The measured sign and a persisting body remain distinct tests.

## What moving the reference changes

The [complete calculation](groups.json) uses 25,200 words per layout on the unmarked source. For each terminal record count at most one success. For the centre, take all sites minimizing maximum distance in each compatible nine. Include zero on failed trials. Take the minimum and maximum possible central charge across all allowed choices on each record before averaging. These conservative bounds allow even a charge-dependent choice. A particular fixed rule need not attain the extremes.

| Neutral input at count 37 | Fixed companion | Any compatible companion | Uniform mixed control, any | Central mean interval, e |
|---|---:|---:|---:|---:|
| I | .05536 | .22886 | .24127 | [−.06867, +.05469] |
| II | .05276 | .11327 | .12143 | [−.02238, +.02083] |

A fixed assignment loses many matches. The adaptive reader also accepts a uniform mixture of the same inventory at comparable rates. The bounds straddle zero. At count two the only allowed centre on passing records is 1553016904. Its failure-inclusive neutral contribution is +.125087 e. This differs from measuring the centre whenever only the neutral class is retained.

## Does the range carry over to these charged releases?

Start a separate comparison by replacing the central colour 3 with the previously absent colour 2 of identical charge. At a chosen receiver test for 2 on the first possible arrival. At a later count ask the source whether it has 2 again. Require both records on the same copy. This joint event needs no new reply colour. Earlier arrival is excluded by the ordered tree. The unique marker at the intermediate reading lets the first return be tested without confusing it with a marker that stayed home. There is no measured trajectory in between.

Every required step of the first path has nonzero weight. On this neutral ten the absolute flux on either side of a swap is at most six, so |z|≤36 and g ≤ w < π/2. Both the transfer amplitude and the stay amplitude have positive modulus. Along the earliest path the required transfer is an injective swap and a required stay is diagonal. Both maps have trivial kernel on their respective inputs. Disjoint operations are unitary. No detour can reach the same first reading. This proves the same support time even when the other labels interfere.

The [75,600-word calculation](charged.py) checks the first outward and joint returns for 9 destinations × 2 layouts × 2 companion classes. Each measured radius agrees with the calibration. The smallest joint weight exceeds .00097. **A marker changes later charge readings.** On fresh copies without an intermediate measurement the largest change of an unconditioned enclosed neutral mean over the reported stops reaches .03833 e on I and .04530 e on II. The sign of the charge-matched central mean remains negative at 37 on both fixed layouts. [Full comparisons](charged.json). The calibrated range transfers. Use the original unmarked launches for the charge profile.

[Replay commands](README.md#units-and-replay). Also run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.audit_gram`. The apparatus checks here are on the registered, fixed-exterior trees. They give neither an unrestricted exclusion of binding nor a reason to change the booked gauge comparisons.
