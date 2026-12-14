# How tightly do two receipt windows constrain shrinking volume?

**A fixed comoving region could lose less than 0.152% of its proper volume between counts 4000 and 10000** under the timing assumptions below. The bound is sharp even for all six comparisons with observer 0. Requiring two further home reports and the relations between stations to agree with exact light cones in spatially flat geometry excludes this interpretation altogether.

[Calculation](contraction_window.py) · [Receipt](contraction_window.json) · [Checks](test_contraction_window.py) · [Growth comparison](../row_28/scale_window.md)

## 2b · From agreed order to a conditional volume bound

Use the [seven protected v4 histories](../slice202/ranges.md), Level 202 radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. C is observer 0 at offset 1597151118 and B is 1565594273. Each counts from its own home. The reciprocal [receipt threshold](../../../../../Lean/Geometry/ObserverReceiptShells.lean) 3728 gives

* C(0) before B(3728) before C(7456).
* B(10225) incomparable with C(6498) and with C(13952).

Give C equal proper intervals and B any increasing clock. Assume a common spatial metric scaled by a positive nonincreasing factor a(t) in length, fixed comoving positions at distance d and unit conformal signal speed. Require causal access for the first comparison and exact optical misses for both absences in the second. These assumptions go beyond journal order. With f = 1/a and T(t) its integral from C's home,

    ∫[6498,13952] f < 2d ≤ ∫[0,7456] f.

Cancel the overlap and reserve [0,2]. The integral on [7456,13952] minus that on [2,6498] is less than 2f(2). Pair the last q units of the former with the first q of the latter for q = min(j−2,6496,13952−k), 2 < j < k < 13952. This gives at least q[f(k)−f(j)], and the remaining equal lengths contribute a nonnegative difference. Thus

    a(k)/a(j) > q/(q+2),
    V(10000)/V(4000) > (1976/1977)³.

The cube requires three spatial dimensions and the **same comoving region**. These brackets give no equality of proper volumes, no volume for a ball selected anew by radar range, and no source or gravitational attraction. They compare ages within one history. A change between different preparations would require a matched clock and region comparison.

## What the other records permit

Hold f at 1 until 9999 and raise it linearly by δ by 10000, then keep it constant. The late span is 7454 + 3952.5δ. At δ = .00050 the script constructs distances and ordered clocks for every recorded event on each of C's six arms. At .00051 even B fails. With a ramp of width ε ending at 10000 the coefficient becomes 3952 + ε/2. This approaches the strict bound as ε goes to zero.

For each reciprocal threshold h, choose twice the distance strictly between the longest span of 2h−2 intervals and the shortest span of 2h. This works for all six arms because 2h ≤ 7458 and the extra late length is less than two. For remote count b choose the midpoint between

    max(T(b−h)+d, T(min(13952,b+h−1))−d)
    min(T(b+h)−d, T(max(0,b−h+1))+d).

Omit out-of-range hit terms. The span bounds and increasing T separate the limits. Each is nondecreasing and at least one increases at each step, so the remote clock is ordered. Distances can be assigned along separate directions. This leaves comparisons between remote stations free.

**The stronger exact interpretation fails.** Add the [two home reports and Euclidean bearing assumptions](../row_28/expansion.md#two-directions-and-one-joint-clock-comparison). Normalize d to 3728. The late average is below M = 7456/7454. By monotonicity every earlier C increment is below M through 6498, and the average on [6498,7456] is also below M. Since T(7456) ≥ 7456,

    T(j) > (j−2)M    for 0 < j ≤ 6498.

Consequently T(j)/j > .995 for j = 2937,2938, and the increment at 2938 exceeds .995. These are exactly the lower bounds needed for the two home radii and shared increment in the [angular comparison](../row_28/expansion.md#sensitivity-to-clock-calibration). Both timing spans used there lie before 6498, with increments below M < 1.014. Hence the same angular inequalities force that increment below .993. Only the local estimates are reused. No global early-to-late drift bound is assumed. Together with the growth result this excludes either monotone direction on that stronger decoding. Missing journal dependencies can still allow physical access.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.contraction_window"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_contraction_window"
~~~
