# Does one missed exchange hide the moving signal?

**Four continuing counts suffice even when the observers never learn which exchange was missed.** A delay of one, two or three can give exactly the frozen reports. Eight counts give a larger margin using the same detectors.

## 2a · Compare terminal reports

Keep the [scoped range experiment](SCOPE.md), Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. Use 0, 16 and 12 in that order. Place a private colour change at any one sharp source against colour 1. Alternate 16–12 then 0–16, counting every matched record including waits. On each trial permit at most one skipped exchange. Keep its electric wait and all later appointments. The omission can be anywhere since release, including inside the delay. Even the distribution of misses may differ between stopping counts. Require the same preparation and omission distribution across detector settings at each stop. A controller choosing from intermediate location readings falls outside the test.

The [private answer and odd contrast](two_colours.md) survive by the existing proof. To test change, use the four terminal settings ZZZ, XXX, XYY and XXY on a fixed sharp colour as in [the original comparison](SCOPE.md#four-local-settings-suffice-for-the-spatial-tests). From their reported means form R, then

    e = (1,1,1)/√3,     Q = I−ee†,     z = Q R e.

This vector measures interference of the uniform address wave with the two spatial differences. The predictions for any stop n are

    ‖z(n+4)−z(n)‖ ≥ (3−√7)/6 > .059,
    ‖z(n+8)−z(n)‖ ≥ (√63−1)/12 > .578.

Freezing returns zero. Randomly placing the private answer at a uniformly chosen holder and ignoring the choice gives R=I/3, preserving private recovery and spatial contrast but losing z. These are comparisons of ensemble means. No single trajectory, composite stability or rest energy follows.

## 1 · Why averaging cannot erase the change

Remove the common electric phase. Each active contact has matrix I−(1+i)P on the address amplitudes, with P the odd projector. It fixes e. For one sharp launch the uniform amplitude is 1/√3 and the remaining vector has length √(2/3). Thus z has length √2/3 on each coherent history. Use the real inner product Re⟨x,y⟩ on complex vectors.

Write v for the unit direction of z at a chosen stop with no omission. A miss replaces that contact by identity. Relative to the unperturbed endpoint this applies I+(i−1)P′ where P′ is P conjugated by the remaining free turns. A history with no omission uses P′=0. The resulting unit direction w satisfies

    Re⟨exp(iπ/4)v, w⟩ = 1/√2.

The same turn sign on each contact matters. These directions lie in one plane even when the miss is unreported.

For one complete sweep U, in either order, the two eigenvalues on Q are (±√7−3i)/4 by trace and determinant. For the two nominal stops put a and b equal to their respective v multiplied by exp(iπ/4). Their real inner product is −1/8 after two sweeps and −31/32 after four. Form the unit axis h = (a−b)/‖a−b‖. Its component along a is c = ‖a−b‖/2, respectively 3/4 or √63/8. The component of any first direction w along h is at least

    (c−√(1−c²))/√2.

Indeed the component perpendicular to a has length 1/√2. At the later stop the same lower bound holds along −h. Convex averages retain both inequalities. Multiply their sum by √2/3 to obtain the reported margins. The observers need no knowledge of the axis to measure the difference.

**Shortest uniform delay.** Start at 0 and suppress just the first 0–16 turn at count two. The first and third contacts hit only the background. Every setting through count three then agrees with the frozen control. Four is minimal for a guaranteed distinction using two stops with arbitrary starting count.

Under the [original error model](SCOPE.md), error ε per diagonal and sign mean changes a difference by at most 2√6 ε. Even allowing that error on both the prediction and frozen control, ε=.005 suffices at four counts and .05 at eight. These are precision requirements. The [checks](test_missed_visit.py) verify both powers in integer units, use the native generators for every miss position at sample stops and reconstruct mixed trials from the local frequencies.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_missed_visit"
~~~
