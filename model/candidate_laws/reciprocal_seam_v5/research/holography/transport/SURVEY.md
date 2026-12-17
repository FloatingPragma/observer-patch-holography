# Can the five stations lie in a plane?

[Experiment](README.md) · [Prediction](survey.py) · [Checks](test_survey.py) · [First receipts](../receivers/README.md)

**2b · A finite survey.** Observer 0 and six other receivers compare
their first records of five stations. Two stations are themselves receivers.
Use these records to place detectors. The negative signal is measured later
on prepared copies. No first record describes its later motion.

Use the [Level 202 registration](PLAN.md) and add 1597150000 to the short
names. C is 1118, X is 1106, Y is 1119 and Z is 1113. The distant receivers
B, B⁻, B⁺ are 1565594273, 1565594284 and 1565594275.
The first five rows run along the guide. The last two are survey witnesses.

| Origin | C | X | Y | Z | B | B⁻ | B⁺ |
|---|---:|---:|---:|---:|---:|---:|---:|
| P = 790 | 2 | 3 | 3 | 1 | 3728 | 3727 | 3729 |
| Q = 796 | 3 | 2 | 4 | 2 | 3729 | 3728 | 3730 |
| R = 785 | 2 | 1 | 3 | 3 | 3728 | 3727 | 3729 |
| X | 1 | 0 | 2 | 2 | 3727 | 3726 | 3728 |
| C | 0 | 1 | 1 | 1 | 3728 | 3727 | 3729 |
| 1114 | 3 | 4 | 2 | 2 | 3725 | 3724 | 3726 |
| 799 | 4 | 3 | 5 | 3 | 3730 | 3729 | 3731 |

## Withhold one receiver at a time

Freeze the 49 receiver exchanges and local enrollment including slot
order. Remove the target column on P,Q,R before inferring a position.
X and C are calibration. This is a retrospective recovery check on
selected origins. It predicts neither additional material history nor
an independent journal on a fresh sphere.

* For each nearby receiver, intersect the complete two-contact balls
  about receiver and origin. Every shortest walk of length at most four
  meets there. Minimize length, then receiver slot, over the joined walks.
  This accounts for shortest walks that tie. The
  [first-delivery rule](../../../openwave/world/RULER.md) identifies
  first counts with shortest enrolled walks.
* At B the B⁺ count less one and the B⁻ count plus one coincide. B⁻
  gives the answer at slot zero. At B⁻ the visible B report uses slot
  zero, so subtract one from B. The B⁻ slot could be 0 or 1 by this test.
* At B⁺ the direct bracket is B's count plus or minus one. The bottom
  of the bracket would tie the earlier slot at B. The direct calculation
  leaves three counts unresolved. It returns **18 of 21 counts and
  15 of 21 slots** without the extra measurement below.

**Extra calibration.** Give the distant receiver its own first report of
799. This uses a reading outside the three targets. The walk back from
799 to Q costs one and to P or R costs two. Subtraction gives the upper
end of each B⁺ bracket. Slot zero via B attains it. At B⁻ the walk
through each target likewise attains the 799 count. If slot zero led
to any target, it would also lead to 799. The 799 report uses slot one.
Slot two leads to B, which is later. This checks all three B⁻ slots.
All 21 count and slot pairs agree with the archived reports.

**Separate prediction from geometry.** Use the two published sets of
receiver coordinates, with their 49 distances checked. In each fold,
retain the six visible columns and the direct count where it is forced.
Use no 799 reading. In each small integer box about C keep the points
satisfying the count and orientation rules below. The two short links
leave a single triple. Both lifts recover the B⁺ counts as well.
All four displays return the held receiver's three differences. The
[Collider comparison](collider.mjs) also checks recovery from the
display plus the receiver's own count for all 28 views.

## Why changing the viewing direction cannot flatten this survey

Allow **real** coordinates in four dimensions, with the largest absolute
coordinate difference as the count. Require the signed face used for
recovery in the World construction. At a near receiver A the maximum
component of origin minus A is its count. At a distant receiver use A
minus origin. Impose these orientations on the named near origins,
including mutual near reports. Use the same spatial projection of
rank three throughout, allowing each receiver its own translation.

Ask P and R for one more comparison each. Each receives Q in one contact.
This follows from the enrolled edges. Require the same distance rule
on these two extra pairs. It is an extension of the seven-column rule.
The published lifts pass it locally. A fit to all other pairwise
distances in the network is a different question.

Translate C to zero. Write D = 3728. The B receipt of C fixes a
coordinate of B at D. The B receipts of X,Y,Z at D−1 force all three
to have coordinate 1 there. All their coordinates are in [−1,1].
The X receipt of 1114 at four requires a coordinate where 1114 is
3 and X is −1. Y and Z see that origin at two, so both have 1 there.
The Y receipt of Q gives a different coordinate where Y is −1 and X,Z
are 1. Z must see both X and Y at two. Only the remaining coordinate
can do this, forcing Z to −1 and X,Y to 1 there. Thus, up to permutation,

    C = (0, 0, 0, 0)      X = (1,−1, 1, 1)
    Y = (1, 1,−1, 1)      Z = (1, 1, 1,−1).

The last three components of B are at most D−2 by its readings of X,Y,Z.
The near counts give

    P = (u, 2, 2, b)      −2 ≤ b ≤ 0
    Q = (w, r, 3, s)      −1 ≤ r,s ≤ 1
    R = (v, a, 2, 2)      −2 ≤ a ≤ 0.

The P–Q and Q–R bounds force r = s = 1 and a = b = 0. Only the
first component can realize the three B counts. Thus u = v = 0
and w = −1. The determinant with rows P,Q,R,X about C is **−8**.
Their images span three directions under every common linear projection
of rank three. The branch station 787 plays no role in this proof.

**Failure without the Q–R comparison.** In either published lift, set
R to (0,−2,2,2). All seven first counts survive and the supplier records
can be kept. The Q–R distance becomes three. The five stations lie on
the hyperplane with normal (0,−1,1,−2). Quotient along the positive
direction (1,1,3,1) and the displayed route lies in a plane. Thus
the Q–R comparison constrains the reconstruction.
No inference about proper angles or a unique metric follows from the count
table. See the [independent bearing test](../common/settled/angular/README.md).
