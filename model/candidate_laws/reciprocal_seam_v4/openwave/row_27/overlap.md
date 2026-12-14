# Three tied deliveries require a travel-time detour

**All three routes via the suppliers take the same number of records as the direct exchange. At least one has a strictly positive optical detour under the geometry test below.** The lower bound is 1−√3/2 ≈ .1339746 in units of half the shortest two-entry duration at observer 0. A flat example reproduces the entire selected order with maximum detour below .134010. This is a resolution constraint on using receipt indices as travel times. It does not select a curvature sign.

[Seven observers](../slice202/ranges.md) · [Exact checks](overlap.py) · [Witness](overlap.json) · [Tests](test_overlap.py)

## A shared causal interval

Use the verified [seven journals](../slice202/ranges.json) of the common primary at Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. C is observer 0 at offset 1597151118. Its three suppliers are 1597151106, 1597151119 and 1597151113. B is 1565594273. The [receipt implication](../../../../../Lean/Geometry/ObserverReceiptShells.lean) turns first home receipts into thresholds for the previous-version order. The thresholds in both directions are

* C to each supplier, one. Between any two suppliers, two.
* C to B, 3728. Each supplier to B, 3727.

For example, C(0) precedes each supplier at count one, each precedes B(3728), and B(3727) lacks the central home. This describes dependencies, with no assumption about which tied supplier forwarded a particular report.

Ask whether these comparisons are exact causal accessibility between **fixed** stations in a stationary reciprocal optical metric. For the comparisons used, a relation requires elapsed coordinate time at least the optical distance. An absent relation requires less. Give every station its own arbitrary increasing list of times, with arbitrary epoch. The only geometric comparison needed is the squared-distance bound below on one shortest path from C to B. It holds in Euclidean geometry and in CAT(0) spaces. No dimension, shared clock rate or conversion to seconds is required.

## Only six central intervals are needed for the bound

Use as unit half the minimum of T_C(j+2)−T_C(j) for j=0,…,4. This normalization depends on the candidate geometry. The operational statement compares a prompt travel-time difference to a local interval on C's clock if that clock realizes the static rate.

Each supplier lies in the causal interval from C(j) to C(j+2) at its count j+1. Hence its distance r from C is at most one. B(0) is incomparable with both C(0) and C(2), so their separation forces L = distance(C,B) > 1.

Take any two suppliers at radii x ≤ y and let d be their separation. Start at count 1 on the outer supplier, alternate between them at counts 2, 3, 4 and end on the outer supplier at 5. Each adjacent pair is incomparable. Thus the elapsed time between the two ends is less than 4d. It is at least T_C(4)−T_C(2)+2y ≥ 2+2y since the outer supplier's first event precedes C(2) and C(4) precedes its fifth. Consequently

    d > (1+y)/2.

This argument tolerates arbitrary variation in clock speeds. It tests absent dependencies at four short comparisons. A physical path that is possible without producing a dependency can break this inference.

## How three overlaps constrain one path

Let e=r+distance(N,B)−L be the optical detour for supplier N. Suppose all three detours are at most u=1−√3/2. At distance t from C along the common shortest path let X be the corresponding point. Require the following comparison, with s=distance(N,B).

    distance(N,X)² ≤ (1−t/L)r² + (t/L)s² − t(L−t)
                   ≤ (r−t)² + 2tu.

The first line is the Euclidean comparison triangle bound. The second uses s=L−r+e and 0 ≤ e ≤ min(2r,u). The same X must work for all suppliers.

If the middle radius is at most ½, use the two smallest, x ≤ y ≤ ½. At t=y/2 the triangle through X gives d² ≤ y²+4yu < (1+y)²/4. Check the endpoints by convexity of the difference.

Otherwise take the two largest, ½ ≤ x ≤ y ≤ 1, and t=(x+y)/2−u. This is between zero and L. Twice the sum of the squared distances to X bounds their squared separation, so

    d² ≤ (y−x)² + 4u(x+y) − 4u² ≤ (1+y)²/4.

For the last inequality subtract the right side and maximize in x by convexity. At x=y the difference increases with y and reaches zero at 1 since 8u−4u²=1. At x=½ the difference is convex in y, negative at ½ and equal to ¼−2u < 0 at 1. Both cases contradict the strict separation. Thus at least one optical detour exceeds u.

## An almost matching control

Use the supplied integer positions in [the witness](overlap.json) divided by one million. Give each clock unit rate and zero initial time for this example alone. All 21 pair distances lie strictly above the preceding integer and at or below their observed threshold. Hence this single flat three-dimensional placement realizes every pair relation on the 86,526 panel commits. Integer square roots bound the largest detour by .134010. The test verifies the reverse comparisons and changes one supplier threshold to break the check. It covers the seven stations only. [Other home events](../slice202/ranges_limit.md) can already exclude a stationary flat extension under affine clocks.

One further test would time immediate returns from B by the direct path and by each named relay, with the outward leg held fixed and turnaround delays independently calibrated. At least one total interval should increase by more than the bound in C's units, if the same geometry and prompt paths apply. The archived deliveries are no such timed echoes. No bend, gravitational delay or mass was inferred.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.overlap"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_overlap"
~~~
