# Can observers retain a record of three moving fragments?

**If the two gaps open on at least half the launches, leaving a record of the relative spacings must alter the next sweep comparison.** This holds at any age on either low pair. No fragment has to be compact, no absolute position has to repeat and no velocity is prescribed. The distinction is between separating with a readable shape and separating coherently.

[Certificate](packed_range.json) · [Exact arithmetic](packed_range.py) · [Checks](test_packed_range.py) · [Earlier sharp flanks](free_return.md) · [Coherent separated control](phase_bands.md)

## 2a · A test on the same releases

Use the [457 named holders](front_gap.json) on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Park the companion at 1557807087 with the upper N or lower P, and number the mobile holders 0…455 from 1557807085 to 1557806862. Supply the [two low lines](free_pair_gap.md) at 446…455 before A, allowing every mixture and superposition. Keep faces parked, exterior zero and every electric write. Holders count matched continuing records from release including waits. Use the registered A…G sequence with no intermediate reading.

At a chosen count n order the occupied addresses x₁ through x₉. Require at least one vacancy after rank three and after rank six. On success report all eight consecutive differences modulo 15. Merge failures into one answer. This leaves overall translation, large changes in relative spacing, charge order and all colours unresolved. An additional [three-group sign test](tagged_open.md) only narrows success.

| Comparison | Ideal upper limit |
|---|---:|
| Independent copies at n and n+7 give the same successful answer, all attempts | .5321 |
| A successful answer at n repeats seven counts later on the same guide, conditional on that answer | .0641 |
| One specified successful answer at any unmonitored age, N / P | .950 / .956 |
| Any successful answer if its record leaves the sweep contrast unchanged, N / P | .469 / .496 |

The first two limits hold on any input of this inventory. The second requires the instrument to leave the recorded subspace intact immediately after reading, with subsequent unmodified visits. The last two use the calibrated launch. Only the first and third comparisons use ordinary terminal occupancy alone after launch.

Compare the [one-sweep fringe](free_return.md) on untouched copies and on copies with the shape recorded immediately before the fringe. Use the same supplied coherent bypass, compensating 7×446 k²/108 per sweep for k=0 N or −3 P. Score the destructive port +1 and the other −1. The mean is −Re⟨F⟩ for the compensated next seven visits F. The launch lower bounds c=.65 N and .63 P allow .0001 absolute error on each of the four calibration probabilities. They apply at any n since the next sweep is the original sweep conjugated by the elapsed prefix. Copying only the answer coherently to an orthogonal register and retaining it is a supplied operation. Ignoring the register then removes the interference between different answers. No record is taken on the free arm.

Write p for the total split probability on a terminal sample. With b=.253009 proved below, the recorded arm's contrast is at most 1−(1−b)p, even with perfect coherence within each answer. Consequently

    contrast loss ≥ c − 1 + (1−b)p.

At p≥1/2 this exceeds .02349 N or .00349 P. Use a lower confidence bound for p. Total absolute error .0001 per arm probability costs .0004 in contrast difference. These are resolution requirements. The last row of the table requires no change in contrast. It does **not** cap the unobserved probability of opening two gaps.

## 1 · Why translation cannot hide the record

Let S project onto one successful answer. We show ‖SFS‖ ≤ b, keeping all interfering alternatives. In one sweep every link serves once. A vacancy transfer moves a rank one place, and a contact between occupied sites preserves their positions. A rank moves at most seven places so a consecutive difference changes by at most fourteen. Equal residues force exactly equal differences. Thus each allowed endpoint layout is a common translate by an integer r. Layouts of different exact shape do not communicate in this block.

For the [registered turn](../../SPEC.md#the-local-comparison) facing a vacancy, the two squared cuts differ by at most 27 on either inventory. The arithmetic enumerates the possible preceding charges and bounds the decreasing sinc by its Taylor polynomial through degree six using 333/106 < π < 355/113. Transfer probability lies between .497 and 1/2. Write a=√.503. The stay block has norm below a and the directed transfer block norm at most 1/√2. Each maps distinct input words to distinct output words. Other exchanges and waits are contractions.

* At r=0 every occupied-vacancy boundary has to stay. A changed occupancy count across its cut cannot be restored because that link serves only once. With g internal gaps and k vacant ends this gives block norm at most a^(2g+k).
* A translation by r≠0 needs 9|r| directed vacancy transfers. Across each intervening cut the change of left occupancy fixes the direction and the required net count. A count greater than one is impossible. Otherwise there are 9|r| distinct forced contacts by summing the changes. Restrict just these contacts and keep every other gate coherent. The block norm is at most 2^(−9|r|/2).

At a layout with k vacant ends at most k directions are possible, for incoming as well as outgoing blocks. The sum of block norms in each row and column is bounded by

    a^(2g+k) + k/(16√2−1) ≤ .253009      (g≥2, k=0,1,2).

The row and column sum test on the component norms gives the operator bound. This includes shapes that touch **both** walls. They cannot translate at all.

On independent copies put u and v equal to the probabilities of one answer at the two stops. Stacking S and SF gives u+v ≤ 1+b. For h=(u+v)/2 we have uv ≤ h². Over all successful answers the h sum to at most one and each is at most (1+b)/2. Concentrating as much as allowed in one answer and the remainder in one other gives Σuv ≤ (1+b²)/2. The conditional repeat on one guide is bounded by b². For an untouched input the [angle bound](free_return.md) gives each individual probability at most (1+bc+√((1−b²)(1−c²)))/2. The single-answer limits include .0001 terminal error.

## A smaller record

Require at least three vacancies per gap and retain only x₄−x₃, x₆−x₄ and x₇−x₆ modulo 15. **For a certain split this smaller copy already reduces the contrast below .6288.** Only these four ranks now have to translate together. Rank five and the outer pairs can move freely.

For a fixed set of four addresses, zero translation forces the four gap-facing stays. In one direction a shift r≥1 requires 4r directed transfers, giving 4^(−r). Each tracked rank's intervening cuts must lose one on the left for rightward travel. Two required transfers on one cut are impossible. The same argument holds with directions reversed.

For rightward travel consider the right end y of each gap. Count m of the two for which link y−1 serves before y, numbering links by left endpoint. At shifts one and two, these m contacts must stay. The right end cannot yet have moved, and the left end cannot reach y−1. Ranks cannot reverse within a sweep because this would reuse a link. If **any** shift of at least two is possible, each left end x must have link x+1 after x. At shift one this forces two more stays at x+1, beyond the two arrivals into the gaps. Three vacancies ensure these contacts are distinct from the previous m. The sum over this direction is therefore at most a^m/4. Indeed if a longer shift is possible it is at most

    a^(m+2)/4 + a^m/16 + 1/48 < a^m/4,    m=0,1,2.

Use reflection for leftward shifts and the inverse sweep for incoming blocks. In these four counts of m each of the four occupied flanks contributes exactly once, since reversing the order reverses its strict priority comparison. By the chord bound a^m ≤ 1−m(1−a²)/2, the average of incoming and outgoing sums including zero shift is at most a⁴+(1+a²)/4=.628759. Bounding each product of component norms by their mean square proves this **numerical radius** bound on |⟨F⟩| in one answer. It is not a repeat probability bound.

## Controls and limits

At launch neither low pair has room for two internal gaps. The copy leaves its fringe unchanged. In contrast the [separated preparation Y](phase_bands.md) matches the full first fringe and neutral-sector weights yet leaves all eight spacings open and both ends empty through 21 counts. For its recorded arm use g=8 and k=2, giving b<.09456. The initial contrast loss exceeds .555 N or .535 P. Holding every exchange with the electric waits retained permits perfect repetition of any sharp shape. The tests also exercise translation on a small native path and the three-difference comparison with a freely moving middle rank.

A diffuse coherent escape remains possible. The result detects a disturbance required to leave this record, with no assumed price for reading or erasing it. It does not cap the [supplier work](tagged_budget.md) accumulated on this free schedule, establish an intrinsic breakup or rest energy, or extend the [separate OW-04 quartet proof](../row_04/SCOPE.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.packed_range"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_packed_range"
~~~
