# At equal launch price the two triples stay distinguishable

**At every chosen stop through 1,400 writes, the touching CLC release
has both spacings below 20 links with probability above .984.** A separated
CLC release at the same sharp price retains a spacing of at least 50 links
with probability above .99995. These are all-attempt terminal predictions
on the unmonitored guide. They place no restriction on intervening prices.

[Bounds in trillionths](core_flight.json) · [Calculation](core_flight.py) ·
[Three-rank update](core_flight.cpp) · [Checks](test_core_flight.py)

## 2a · A local reading and a spacing check

Use the [two-barrier experiment](two_barriers.md) on mobile 4…449,
Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep its N or P parking, incoming −3 in thirds, fixed exterior, all 445
enrolled links and seven layers including electric waits. These are
simulated follow-ups with supplied preparation, alignment and horizon.

Start just after G. Place positive, lower, positive in that order at
220,221,222 (holders 1557806667, 1557806666, 1557806669), or at
346,347,446 (1557804393, 1557804395, 1557806147). Both have sharp
G price 5605/108 radians per continuing record. The sole G bond is empty.
Allow arbitrary positive colours and correlations. Count matched continuing
writes from release, stopping once per fresh copy. Compare the three occupied
places x<y<z, ignoring subsequent charge order.

| Terminal question | Touching start | Separated start |
|---|---:|---:|
| Either spacing ≥20 | <.016 | >.99995, even for ≥50 |
| Is z≥435? | <10⁻⁸ | >.996 |

The second question needs just the outward field from 1557804677 to
1557804679 (434→435). Only all three contributing to its prefix give
−4 thirds. Resolve that value to better than 1/6 of a charge unit.
Total rate errors below .48 per arm still separate either pair of
predictions. Omitting just the electric term raises the first rate on
the touching launch above .3816 at write 98, as in
[the shorter experiment](fragment_flight.md).

**Earlier excursion premise.** Even the chance of any stock outside
157…285 is below 10⁻⁸ at each stop on the touching arm. Its average
immediately before visits 1…1,400 is below 8·10⁻¹⁰. This upper-bounds
the earlier two-barrier mark, since that requires y≥291. To check the
looser event directly, compare the fields at 156→157 and 285→286 with
−3 and −4 thirds respectively. Only the empty prefix has zero live
charge. The small rates are calculated bounds, not claims of sampling
precision. Nothing here suppresses large electric changes *inside* the box.

## 1 · Carrying the missing amplitudes

Let Uᵢ be a full visit, P project onto all three places in 157…285 and
v₀ the launch. Compute vᵢ=P Uᵢ vᵢ₋₁ without normalization. Keep
ℓᵢ=‖(I−P)Uᵢ vᵢ₋₁‖. The true amplitude minus vₙ is exactly the sum of
the omitted vectors followed by the remaining **full** visits. Thus
its norm is at most aₙ=Σᵢ≤ₙ ℓᵢ, allowing every return and interference.
The outside rate is at most aₙ². If cₙ is the squared norm retained
with both spacings below 20, the opening rate is at most
(√(1−cₙ)+aₙ)². The seven-site direct check also shows why summing
discarded probabilities instead would change the test.

Use [the three charge orders and two colour signs](fragment_flight.md#1--bound-both-the-dynamics-and-the-truncation-error).
A meeting of positives gives 1 or −i. Each sign evolves separately and
the terminal questions mix their probabilities. The numerical box has
3·choose(129,3) entries per sign. At an outward turn with the exterior
empty, keep the exact stay amplitude. The exit norm squared is the sum
of the transfer probabilities weighted by squared input amplitudes on
that rim. The two rim bonds have different appointments. All other
active turns preserve this restriction. Only the calculation discards
exits. Through 1,400 the two bounds on aₙ are .000096 and .000078.

For the separated control compute the first two ranks on 268…404 and
the last on 406…449, using electric waits at artificial ends. Place 405
stays empty in this comparison. The turns then factor exactly, with
pair slopes (5,−21) or (−27,11) and last slope 9 in rungs. Restore the
omitted bonds 267,404,405 by summing 1.58 times the incident occupied
amplitude norm at each service. This exceeds the exchange generator
norm π/2 times that norm by the unitary difference integral. The
resulting total error is below .000463. Bound failure amplitudes for
z≥435 and for the sufficient event y≤375, z≥425 by adding that error
to the corresponding failure norms before squaring.

**Accuracy.** Assume ordinary binary64 arithmetic. The interval check
encloses each gate and phase entry to 10⁻¹³. The compressed step including
its exit output is isometric. Three rank passes, the sign and the phase
cost below 10⁻¹¹ in norm per write, also allowing for the sparse product
on the two-rank comparison (at most four inputs per row). Keep earlier
exit vectors on separate orthogonal coordinates for this numerical
error estimate. Their joint error through 1,400 writes is below
1.4·10⁻⁸, so the sum of their norm errors costs below 5.3·10⁻⁷ by
Cauchy–Schwarz. Allow 10⁻⁶ in aₙ and 10⁻⁷ in each retained probability.
Even 16 roundings per summand at 2⁻⁵² on 1.05 million nonnegative
terms give relative error below 4·10⁻⁹. For the separated pair allow
.00005 in the amplitude sum, covering 600 boundary terms at 1.58
times the accumulated norm error and both component evolutions.

These bounds concern individual terminal stops. They give no probability
of a first passage, permanent confinement or a breakup energy. Equal
initial G prices do not match later switch work. The comparison uses
three live charges from each inventory and leaves the nine-stock
identification, rest ordering and absolute masses open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.core_flight"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_core_flight"
~~~
