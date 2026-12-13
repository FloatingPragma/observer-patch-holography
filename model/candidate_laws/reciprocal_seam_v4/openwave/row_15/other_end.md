# Does moving the held companion to the other end change the result?

**No, when comparing the corresponding stationary lines.** On either side the neutral launch costs .189704 more per four counts. The held positive preparation alone costs 2.630142 before the terminal field, which adds 1/3 on either end. Changing the side also reverses the internal field profile. Keeping the old preparation would test a different question.

[Native check and timing control](test_other_end.py) · [Original two lines](nine_meter.md) · [When the last holder rejoins](nine_balance.md)

## Move the reference on new copies

Keep seats 0 to 8, holders 1557806147 to 1557806850. Use the [same eleven-holder segment](../row_13/escape.md#one-launch-and-one-release) of Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The wiring is archived. The launches and held contacts are simulated follow-ups. Use only ten consecutive holders on each trial. Place the one held U for N or L for P at 1557806145 on the left instead of 1557806862 on the right. Set zero flux outside the ten, retain the terminal electric cost, park the faces, and omit exchange with the companion. The same nine move with internal bonds (6,2), (7,1,5), (4,0), (3) in four matched continuing counts including waits.

Write Q = 0 or 3 for the active nine's total charge in thirds. The left terminal cut now reads −Q instead of a right cut +Q. The active cuts read the same left-to-right prefix formula with −Q added. This is the required write of the moved charge on a new preparation. No through flux outside the ten or transport cost is inferred. Use each preparation's lowest stationary singlet line. Count every trial.

| Stationary reading | N | P |
|---|---:|---:|
| Four local prices including the held cut | 3.153180 | 2.963475 |
| Angle q with sweep factor exp(−iq), same convention | 2.152652 | 2.165413 |

A local prediction involves no phase reference. On independent copies the first active cut in the left P experiment reads **−2.097684** on average, the negative of the last active cut in the right experiment. The odd probability just before bond 1 acts on the left arrangement is **.283828**. This equals the probability just before bond 6 acts on the right arrangement. Comparing both at launch instead gives **.179105** and **.283828**. The difference exceeds .104 even allowing .0001 on each rate. The early reading rules out simply reversing the preparation at the same count.

## Why the local readings match

Reverse all nine active sites, including the positive colour ranks. This permutation preserves the singlet sector. For reversed charges the new internal cut k is exactly the negative of the old cut 7−k. Thus all squared cuts, signed exchanges with their writes and the held electric price map across. The reversed order of visits differs from the native one. The [path calendar identity](../transfer/calendar.md#match-the-clocks-then-reorder-the-visits) conjugates both orders to the same alternating form because each active link occurs once and the total matched duration is unchanged.

The identity works for every common duration factor d near one multiplying **all** the visit generators, including the idle electric terms. Thus the two native sweeps are related by a differentiable conjugation U′(d) = W(d) U(d) W(d)†. For D = i U†∂U, pulling back the new derivative gives

    W† D′ W = D + U† G U − G,     G = i W†∂W.

Projection to any equal-phase block cancels the two G terms. The full stationary duration operator therefore transfers, including its spectrum and ordering. The operator during an individual visit need not transfer at the same calendar count.

For the finer comparison insert a formal factor exp(−iuJ) **immediately before one bond's joint turn**, once per sweep. Use J equal to its odd projector or a projector onto a specific cut reading, reversing the sign of that reading on reflection. This local modification commutes with other links' electric waits and with disjoint turns. In the calendar factorization it replaces just that bond's joint exponential by the exponential times this factor on its right. The same conjugacy proof applies for every u. At u = 0 the derivative price for u is precisely J pulled back through the prefix before the visit. Projecting as above proves equality of these probabilities on corresponding simple lines. No variable exposure is needed to read J on the native copies. A cut reading commutes with every visit except its own, so its distribution on a stationary line is constant at **all** offsets. An odd sign need not be.

The check repeats the [line calculation and residual bounds](nine_meter.md#numerical-scope) at both orientations. The left calculation stores the held label in the last array position with its bookkeeping cut zero, verifies every physical prefix after moving the label to the left, and restores the fixed Q²/108 price per count. This compares the two original nine-site problems. Adding an active site, changing a charge, opening the companion exchange or imposing a separate exterior bias need not preserve the result. The phase and duration orderings remain different. Neither is an absolute rest mass.

## What if the far end is vacant?

Keep the left companion fixed. Add holder 1557806862 at the right as a vacancy with zero cut. Restore only exchange 8 during C. All eleven now count the same four records per sweep and the fixed left cut still contributes Q²/108 per count. The nine occupied sites in the ten mobile positions have the same total charge as before. The test uses the original held launches on the left, **without** choosing new [mobile lines](../row_14/mobile_charge.md).

On each fresh copy choose the sweep and pre-visit reading as in the [duration test](nine_balance.md#one-measurement-on-both-releases), using all ten links, including the fixed one. A uniform choice of sweep from the first n reads the cumulative mean. Only the final copy's chosen reading is made. The recorded input here is the calculated stationary preparation and the predictions are per attempt.

| Sweeps n | N mean | P mean | N minus P | N minus P on the symmetric control |
|---|---:|---:|---:|---:|
| 1 | 3.945091 | 3.757667 | +.187424 | +.117138 |
| 10 | 4.042336 | 3.861299 | +.181038 | +.119794 |
| 100 | 4.220896 | 4.054393 | +.166503 | +.125762 |

**First contact with the vacancy.** Before C the last position is certainly empty and its neighbour occupied. Their swapped and unswapped inputs are orthogonal. Engaging exchange at C adds π/4 to the mean on both launches. After C the holder at the far end can report positive, lower or other. Its probabilities give the field gain

    W = [Pr(positive) + 9 Pr(lower)]/108.

This is **.006513 on N and .008793 on P**. The joint turn conserves its own field-plus-exchange price, so the exchange term falls by W. Switching it off pays back π/4−W. The new exchange commutes with every other cut and with all the other exchanges in C, D and the next A. Its own cut can change and contributes W more than the held value at D. Thus the first sweep's duration sum is exactly the held sum plus π/4 + W. The change of the *first active generator* from count 0 to count 4 is just W, including the switch back to A. These different answers refer to different measurements.

**A permanent restriction.** Resolve the charge layout on terminal copies, leaving the vacancy and U alternatives coherent. There are k neutral positions, k = 2 on N and k = 3 on P. At each layout project onto the uniform sum of the k possible vacancy ranks. This requires a supplied coherent neutral-order comparison. The projection commutes with every cut and exchange. Exchanging two neutral positions just permutes the k ranks. All other exchanges preserve their order, acting on charges and colours identically for every rank. The vacancy at the right starts in one sharp rank. Hence at every chosen stop the projection succeeds with probability exactly 1/k. Even the whole symmetric sector containing the selected mobile lines can accept at most that much of the unconditioned release.

For a separate control prepare the normalized symmetric projection at the start. This changes occupancy, retaining the initial electric and colour reports. Use fresh copies of this preparation for the last column. **Every individual sweep** through 100 has positive N minus P, with minima .076008 on the sharp vacancy (sweep 4) and .010682 on the symmetric control (sweep 52). Neither unlocking alone nor selecting only that symmetry gives the reversed stationary comparison in this window. The calculation does not bound the sign thereafter.

The replay uses all 2,520 layouts per charge, each with five signed colour directions. Assuming the held preparation errors above, the symmetric normalization costs at most a factor √3 because its probability is fixed. At a sweep sum norm below 32, even 6 × 10⁻⁷ error in each normalized input changes the difference by less than .00008 at any delay. Allow another .0001 for propagation and evaluation through 100. These budgets preserve the signs. They do not assert achieved sampling accuracy.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_other_end"
~~~
