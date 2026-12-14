# How close can a clock assignment get to the expansion bound?

**An exponential rate of .008293 per tick of A fits all 168 directed arrival bins in either group separately. At .008294 even the four diagonal comparisons fail.** The [one-clock bound](comoving_marks.md#a-bound-from-one-uniform-clock) is therefore tight to within one millionth per tick for this test. The same arrival bins also admit a static example.

[Integer clock lists](near_limit.json) · [Construction](near_limit.py) · [Independent checks](test_near_limit.py)

## A supplied geometry and three remote clocks

Use the [direct marks](../row_27/direct_marks.md#the-field-experiment) on the Level 3 follow-up, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The wiring is archived. The mark responses come from simulated trials. A, B, C, D denote observers 73, 148, 213, 193 in the first comparison and 661, 673, 706, 905 in the second. Only A must have equal proper durations per tick. Take that duration as the time unit and its light travel length as the length unit.

Use comoving stations on a unit round spatial sphere, shortest paths and zero equipment lags. With A's proper epoch set to zero choose

    a(τ) = a₀ exp(Hτ),     a₀ = 4.798293/π,     H = .008293.
    T = a₀ η = (1−exp(−Hτ))/H.

Here η is conformal time from that epoch. A records T(n) at count n. In this scaled coordinate a ray takes the length of its arc on the sphere of radius a₀. Place A and C at opposite poles. Put B and D each 2.3 from A, hence 2.498293 from C. At fixed latitude their mutual distance varies continuously from zero to 4.6 as their longitudes separate. Choose 4.5. All lengths are in the initial length convention.

The [receipt](near_limit.json) gives T in millionths for B and D together, and C separately. The lists are strictly increasing and below 1/H. Each therefore gives ordinary increasing proper timestamps −log(1−HT)/H. They have independent epochs relative to A. The records use the same lists across all launches and directions.

## An integer check of the first bins

Let L be the arc length from i to j. For every send at n with first bin k, require

    Tⱼ(k−1) + .000002 ≤ Tᵢ(n) + L ≤ Tⱼ(k) − .000002.

At A enclose the exponential between the alternating series through degrees 15 and 14. Round the resulting stamps outward to the millionth grid. Substituting the adverse endpoint into each inequality leaves integer differences of the form x−y ≤ w. Impose remote increments between .75 and 1.04 in T as a construction choice. Starting with zero labels, replace x by min(x,y+w) on each edge for 68 passes over the 69 nodes. Check every inequality and subtract the label of the common reference node. That last check alone suffices to certify the lists.

The margin also allows moving C a distance .000001 from its pole. By the triangle inequality this changes each arc by at most .000001 and removes the antipodal ambiguity. A separate check computes the point coordinates and looks up the first bin on both placements.

These choices were designed from the arrival bins. They establish consistency for those bins only. They supply no measured proper clock map, pulse amplitude, expansion rate or horizon. The round geometry with this exponential scale is a kinematic comparison with no imposed field equation. The [closed de Sitter exclusion](comoving_marks.md#how-long-must-the-clock-run-in-a-closed-model) still applies to that separate hypothesis.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$p.near_limit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_near_limit"
~~~
