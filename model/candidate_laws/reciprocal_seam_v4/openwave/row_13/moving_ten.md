# Can all nine stay inside a sliding ten-seat interval?

**Every window of 17 stops starting after A gives at least 2/647
probability of exceeding ten seats at a prescribed random stop.**
The interval can move and the nine members can rearrange. This holds
on both full 456-seat releases at arbitrarily late ages, even on inputs
correlated with other records. It rules out perfect confinement at the
original width. A cluster with tails can pass this test.

[Integer receipt](moving_ten.json) · [Calculation](moving_ten.py) ·
[Independent checks](test_moving_ten.py) · [Shorter guide](span_window.md)

## 2a · The terminal comparison

Use the [two low lines](neutral_window.md) on each inventory or any
input with the same stocks and exterior. The Level 202 r7904
[registered path](front_gap.json) has release `20261203-electric-seams-v1`,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 with an upper U on N or a lower on P. The remaining
holders 1557807085 through 1557806862 in path order are sites 0…455.
Keep the six positives, m uppers, 3−m lowers, 447 vacancies and initial
cut 0 or −3 in thirds respectively (m = 1 or 2). Keep every electric
write live and the transverse faces parked. Match the seven local
continuing counts A…G including waits. This is a predicted follow-up.

After any chosen number of complete sweeps, stop a fresh copy at
count 1…17 with relative weights

    49 84 84 84 84 84 84 84 94 94 84 84 49 35 84 84 49.

Ask every holder for occupied or vacant, counting U as occupied.
A hit means the largest and smallest occupied indices differ by at
least ten. Include all attempts. No interrogation precedes this single
stop. If only C on 445–446 (1557806145–1557806147) is withheld, with
its electric wait kept, an input on 446…455 gives **zero** indefinitely.
On the unchanged schedule, 2,500 independent trials miss all hits
with probability below .00044 per inventory, assuming exact readout.

## 1 · Why interference cannot cancel every opening

At each stop there are 448 packed patterns and 447 × 8 with one
interior vacancy that fit in ten. Group patterns across one matching
by the occupancy count of each active bond and of each idle seat.
Each block has invariant mass w. There are 2ᵈ patterns in a block
with d singly occupied bonds, including patterns too wide for the list.

On a singly occupied bond the stay block has norm below 5/7 even
with all other alternatives left coherent. Indeed both electric
readings lie between −6 and 6. With g = π/4 the hop probability
is (g sin u/u)² where u² ≤ (11/14)² + (1/6)². Using g > 157/200
and sin u/u ≥ 1 − u²/6 gives probability above 24/49. Disjoint
exchanges update their own electric writes and commute. This also
bounds the stay norm with arbitrary spectators and phases.

Begin with the narrow list at each of seven phases. Consider the
remaining entries of one block on either side of a matching. Write
a and b for **excluded** mass in that block at the two stops.

* If one list is empty then w ≤ a+b.
* If both lists force the same orientation on any one singly occupied
  bond, w ≤ (7/2)(a+b). Indeed the projections onto the two lists,
  pulled to the same side, have overlap norm at most 5/7. Their sum
  has norm at most 1+5/7 by the two-projection block matrix bound.
  Hence 2w−a−b ≤ (1+5/7)w.

Delete both lists in either case. For h equal to 1 or 7/2, the deleted
mass on the first side is at most (h−1)a+hb. Exchange a,b on the
other side. Use only exclusions from the preceding round. After eight
rounds the post-B list is empty. A deletion supplies an inequality,
not a statement that its probability is zero.

For reproducibility start with unit mass at count 9, after B.
Substitute the deletion bounds in reverse round order using **actual**
times, one earlier or later on crossing a matching. For a subset on
one side of a block, use its largest coefficient on the entire remaining
list. Add the resulting nonnegative coefficients of earlier exclusions.
At each end of each matching use the largest wide-pattern coefficient
over blocks, which are disjoint. Include the initial wide mass at 9.
The [checker](moving_ten.py) uses integer units of 1/256 and obtains
4 ≤ ∑ weights[t] Pr(hit at t). This proves the randomized test.
Adding shifts by seven counts uses weight at most 262 per count.
The limiting inferior of the average terminal probability over all
counts is therefore at least 4/(7·262) = **2/917**. There is no
claim about a measured first exit or about infinite volume.

## Any 20 consecutive stops

Observers can choose a common start record at **any** phase, including
release. On a fresh copy wait t more writes for one occupancy check,
where t = 0…19 has the following relative weights in order.

    49   seven 84s   four 94s   seven 84s   49

This gives at least **2/825** hit probability without reading the phase.
Choose the delay independently of the starting copy and phase. The
seven-write schedule must continue unchanged. A uniform delay alone
guarantees **1/470**.

For this separate bound take ten deletion rounds. All seven lists
empty. Start substitution at t = 9 for each of the seven possible next
matchings at t = 0. The checker verifies that every step used joins two
stops in 0…19. In particular the potential t = −1 endpoint of a
ten-round expansion is unused. For each next matching the
[weight row](moving_ten.json) again gives 4 ≤ ∑ weights[t] Pr(hit at t).
The largest row sum is 1398, so using the known phase gives **2/699**
or better. The column maxima are the displayed weights, with sum 1650
and maximum 94. These give the two phase-independent bounds directly.
The 17-stop result alone would need 23 arbitrary consecutive stops
to guarantee an aligned window by containment.

## Why charge histories alone can hide a wider launch

Fix each charge layout and reflect by I−2H, where H projects onto
the positive spectrum of the [upper erasure comparison](free_sector.md)
B†B. This supplied alternative commutes with all registered visits,
charge reports and full-exchange signs. Histories made from those
operators, including selective outcomes, agree on the original and
reflected launch. Here the corresponding detector operations must
also respect H, so a record distinguishing U from vacancy is excluded.

For the ideal low lines the m uppers are uniform over m+1 neutral seats
inside 446…455 per charged layout. With M = 447+m total neutral seats,
the weight p on H is 2/M on N and (4−6/(M−1))/(M−2) on P, by the
[incidence calculation](neutral_decoder.md). Permuting the inner
neutral seats shows the projection of H applied to the launch back
onto all nine inside is p times the launch. Hence the reflected
probability of at least one upper outside is 4p(1−p). The 446 outer
seats are permutation symmetric. At least 443/446 of this probability
has an upper at index ≤442. At least seven charges stay inside, so
one is at ≥452. The reflected launch therefore already hits with
probability above **.01765 N and .03511 P**, versus zero originally.
A direct occupancy test distinguishes them. Calibrated empty references
also permit [early sign reconstruction](neutral_window.md) on inputs
known to have those references.

The bound concerns width alone. It leaves the long-lived fraction,
the identity of any detached constituent, a breakup energy and both
rest masses open. It does not assign the widening to a binding force.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.moving_ten`
from the repository root.
