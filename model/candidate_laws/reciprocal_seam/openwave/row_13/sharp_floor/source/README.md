# Two strict openings leave the sharp neutral pattern at work 1/3

**Five booked exchanges suffice.** At 0 and 9 both lower readings stay with probability 1/4 given the preparation and the two admitted openings. The six colours come back, two new upper singles are recorded at 8 and 38, and every electric displacement returns exactly. Five independent odd-port tests also identify a joint colour signal across all six tips.

[Replay](prepare.py) · [Calculated readings](result.json) · [Independent checks](test_source.py) · [Endpoint comparison](../study.py)

## Opening, release and timing control

Use the 80 holders of observer 0’s complete Level 1 chart in release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Only the enrolment is archival. The following openings are commissioned simulations on fresh copies. The actual archived strict contacts are different.

Prepare doubles at 0 and 9. Give their six neighbours the [joint colour determinant](../../../row_12/production_current/measure.py), with its ordered tip pairs at (3,16), (6,37), (4,11). All other sites are vacant. In raw thirds each double reads −3 and each tip +1. With outward incidence D choose mean E = −Dᵀ(e₀+e₉), zero magnetic mean and the calibrated common transverse vacuum. The six nonzero seams carry one unit inward each. This gradient realizes every sum with zero face circulation. Its work above that vacuum is 6/18.

Use the [existing within-block schedule](../../gradient_release/CYCLES.md). No free face interval separates these operations. The ordering, blanks, service admission, preparations, herald and exchange apparatus are supplied.

1. Exchange 4 with 8 and 37 with 39. Each colour moves to a vacancy. These two currents raise the work to 8/18. The only double–vacancy contacts are now 0–4 and 9–37.
2. Admit both [ordinary strict services](../../../../electric.py). Each has four equal-weight outputs, including both private coin values. A lower staying at the double writes zero current. A moving lower writes three thirds. Keep all coin results.
3. Repeat the two booked exchanges, then exchange 39 with 38. Run these bookings on **every** output. Read lower L or upper U at 0 and 9 without recording any colour name. On LL the two colour currents cancel their first moves exactly because the new uppers have the same electric charge as vacancies. The last exchange carries zero charge. The peak field work on this branch is 4/9 excluding detector tests.

| At 0, 9 | Conditional probability | Work after delivery |
|---|---:|---:|
| LL | 1/4 | 1/3 |
| LU | 1/4 | 3/2 |
| UL | 1/4 | 1 |
| UU | 1/4 | 13/6 |

The two minus signs on LL cancel. Each of the four accepted collar combinations retains all 48 colour amplitudes. Verify occupancy separately from charge. On LL the groups (0,3,16), (9,6,37), (8,4,11) read −1, −1, +2 thirds. The second upper at 38 is two contacts from the nearest core site. The ten singles and remaining vacancies allow only quiet primary services. At every subsequent continuing record count, [c2–c6](../../../../SPEC.md#declared-construction) preserve the gradient and common vacuum, with no displacement of any moving mode. All colour words have the same electric history. The declaration of this opening already supplies the initial charge pattern and low work. The native services supply the two pairs of weak readings.

**Failing control.** Insert one field interval between the two services taken together and the return bookings. The same LL occupancy and charges survive. Four faces now have a unit curl in magnitude, with areas 29/6, 1, 1, 1. After the bookings, the extra magnetic displacement B is the area-weighted negative curl divided by three and the extra electric displacement is CB/3 for oriented face matrix C. In the [conserved square](../../gradient_release/README.md) the electric and mixed terms cancel. The raw residual squared is BᵀAB = 31/87. The work rises to 553/1566.

## Identify the six colours without copying their names

On separate accepted copies compare idle against a calibrated transposition. Follow a shortest path then retrace every edge except the last. All intermediates return. Equal tip charges make the net displacement zero on every traversed seam. The odd port reads (1−⟨swap⟩)/2. Of fifteen tip pairs only the three prepared pairs return odd with certainty. Every other pair gives 1/2. Their unique common neighbours are 0, 9 and 8 respectively. Recording all colour names removes certainty from every pair.

Two more tests exchange entire ordered pairs, first pair with second or second with third. These take 18 and 6 bookings. Both return odd with certainty. Copying just the missing colour of each pair preserves the three internal odd tests but reduces both whole-pair tests to 1/2. The detector needs coherent route control without a field interval during each test.

**Why five readings suffice.** On the calibrated three-colour tips let A be the sum of the three internal even projectors and B the sum of the two whole-pair even projectors. The internal tests commute. Unless all three pairs are antisymmetric, A is at least one. Its kernel is invariant under the block swaps and consists of three copies of the three-dimensional antisymmetric pair space in tensor product. There the sum X of the two block swaps satisfies (X²−I)(X²−4I) = 0 by the permutation relations. Thus 2B = 2I+X has gap one above its zero space, the unique alternating determinant of the three pairs. Consequently the determinant probability is at least 1−⟨A⟩−2⟨B⟩, also for mixtures and unread references. Five odd probabilities each at least 1−ε give at least 1−7ε.

Across all 31 nontrivial unordered splits of the six tips, squared overlap with a product is at most 1/3. For each split reshape the unnormalized sign tensor into a matrix M. The replay checks that MMᵀ has trace 48 and is annihilated by a polynomial with roots only in 0, 3, 4, 8, 16. The largest squared Schmidt coefficient is therefore at most 16/48. Independent tests reconstruct the unique alternating vector by signed permutations on all 729 words. The bound survives arbitrary mixtures of different splits. Absolute odd-port errors below 2/21 suffice to exclude such mixtures on the stated colour support. This checks a supplied joint signal. It cannot exclude remote coherent fragments or a split isolating only a weak holder.

From the research root omit both flags to use only the bundled release and Python columns. With the flags the replay checks the mounted manifest and compares every local column to the sibling Collider binary.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.sharp_floor.source
.venv/bin/python -B -W error -m "$m.prepare" --archive --collider
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -o consider_namespace_packages=true -q --pyargs "$m.test_source"
~~~
