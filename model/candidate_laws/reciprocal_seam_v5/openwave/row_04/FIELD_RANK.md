# Why the twelve paths are planar, and a four-home exception

**OW-04 · 2a and 2b.** The seven receivers resolve a **nonplanar
vacancy response** on a different four-home path. This uses a supplied
hold on one eligible exit. If every eligible exit must stay active and
every active position must be unique in all four World views, every
connected release with at least three positions on this sharp shot
is confined to a plane in each view. Enlarging the display cannot
change that conclusion.

[Receipts](field_rank.json) · [Reader](field_rank.py) ·
[Tests](test_field_rank.py) · [Twelve paths](FIELD_SITES.md) ·
[World reconstruction](../world/README.md)

## A test outside the complete-component screen

Add 1,565,594,000 to the names. On [Level 202](../../cloud/receipts/level202-r13952/manifest.json)
v5 shot 0 use the sharp terminal loads and signed electric records.
In path order B−, B, B+, J = 284, 273, 275, 274 the loads are
$(1,1,1,0)$, charges $(-3,0,1,0)$ in thirds and successive outward
internal links $(0,0,1)$ from the archive's zero reference.
The only vacancy starts at J. All three positive colours at B+ give
the same vacancy rates. Start fresh copies on this recorded branch.
Keep the exterior fixed, including J's double neighbour 286 **and
B−'s single neighbour 287**. The latter has no four-chart singleton
registration. Omitting this hold invalidates the four-site prediction.

Apply the [v5 release](../../SPEC.md#release-and-detection) in recorded
order 15, 20, 28 along the path. On separate copies for each stop ask
each home only whether it is vacant after its own list has repeated
$n$ times. This gives $n,2n,2n,n$ visits respectively. The clock counts
these local visits, not the numeric priority gaps.

| Lists | B− | B | B+ | J |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 1 |
| 1 | 0 | 0 | .499789 | .500211 |
| 2 | 0 | .249756 | .590106 | .160138 |
| 3 | .124857 | .561679 | .148734 | .164731 |

These are follow-up predictions, not additional archived counts.
Copying the full word after every contact reduces B at list 3 to
.249925. The tested release leaves intermediate positions unread.

At observer 0 in the first chart the positions are $(-3,-4,-2)$,
$(-3,-4,-4)$, $(-3,-6,-6)$ and $(-2,-4,-6)$. In **each** of the
four charts their affine determinant is $-4$ in path order. Changing
receiver translates all four points. From J the vacancy can travel
at most one edge per list because the next contact has passed.
Thus in the order B+, B, B− the three rows after launch are triangular.
The absolute determinant of the three displacements of the mean
vacancy position from J is four times the product of the three
first-arrival probabilities, about .06234. It stays above .05 with
simultaneous absolute errors .01 per probability and the exact causal
zeros. This is a rank-three response along a bent path. It establishes
neither three independently steerable momenta nor a physical ruler,
a proper speed or an individual trajectory.

## Where the plane comes from

Let $r,b$ be the C and B opening counts and $a_i=(1+r-t_{A_i})/2$.
Use the [public lift](../../research/holography/receivers/glue.py)
with far-port class $s$, $D=3728$, narrow or wide width $d=4,1674$
and quotient $m=1,2$. In C's view $Y-mZ=x_2-mx_3$. For the ordinary
class $s=2,b>1$, with all three leads $a_i=1$,

$$
x_2=\min(r-2,D-d),\qquad x_3=\min(r-2,D-4).
$$

For $r\ge3726$ both saturate. Consequently $Y-mZ$ is respectively
$0,-3724,-1670,-5394$ in chart order, giving $\Delta Y=m\Delta Z$
for any two such origins. All 78 active and barrier reports in the
twelve paths are here. With fewer than three leads in this ordinary
class $x_3=r-2a_2$, $x_2=r-2a_1$, except the wide chart caps $x_2$
at 2054 when $a_1=1$. The far anchors and other port classes use the
explicit exceptions in the lift. There is no global plane identity.

The census code is $1000(a_0+2a_1+4a_2)+100s+10t+[b\le1]$,
where $t=[r\ge2056]+[r\ge3726]$. The saturated class 7220 contains
40,888,525 of 152,773,440 shared openings but **2,486,781 of 2,486,794**
origins having unique positions in all four charts. Of the remaining
13, respectively 4, 1, 2 and 1 also lie on the stated planes.
[The Collider field lists](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--spatially-isolated-responses)
have just two exceptions among 896,813 sustained readings, positive
1597150788 and neutral 1546451674. These totals describe selection,
not the dimensionality of the entire reconstruction.

**Closure test.** Inspect only those 13 exceptions. Set aside doubles
and unenrolled links. Each enrolled neighbour that remains and also
has unique positions belongs to the same 13. Reject an active home
with a remaining neighbour lacking unique positions, then propagate
rejections along the remaining links. Only 1565594281 and 1565594283
as a pair and 1597150796 alone survive. Hence no complete component
of three or more active singletons reaches an exception, even if
double barriers need no unique position. This statement uses the
supplied singleton census and terminal loads on this shot. A different
preparation or detection by labels despite coincident positions falls
outside it.

**Calibration control.** The opening counts by themselves do not
force the public lift. On class 7220 with $r\ge3732,b\ge6$, subtract
half a unit from $x_3$ at odd $r$. The first coordinate still saturates
all four near comparisons, the second all three far comparisons, and
the moved coordinate remains within their bounds. Integer and
half-integer Z values cannot newly coincide. On case 2 the first four
positions now have affine determinant $2m$ instead of zero, and
all 28 receiver inversions still return the same seven counts.
This tests only reconstruction from openings. It is no replacement
for the Collider charts or proof of a physical third direction.

## Replay

The checkout tests use the compact exceptions, the aggregate
[axis counts](../../research/holography/receivers/axis.json) and
the fixed chart formulas. The optional Collider check compares every
one of the 9,340 displayed lifts and all three signed field lists.
The archive check hashes the whole joined stream, uses the independently
supplied sorted singleton index and reads material rows only for the
exceptions and their neighbours. The input digests are in the receipt.
A neighbour index is the insertion position in the join, including
when the name is absent. No opening count times a later visit.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_rank"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_field_rank"
python -B -m "$p.field_rank" --ldc ../large-defect-collider
python -B -m "$p.field_rank" --archive "$LEVEL202_FOLDER" --isolated "$ISOLATED_NPY" --join "$MATCHED"
~~~
