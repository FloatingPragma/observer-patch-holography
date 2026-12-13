# Does a link register the wait while its neighbour acts?

**On the tested releases, one wait gives the same electric phase difference as one active visit.** A and B can distinguish that prediction from skipping the electric phase on inactive links. Both rules agree on every measurement of a released single link. Two terminal comparisons on three holders distinguish the rules and a third control that copies the position.

[Readings](calibrate.json) · [Experiment](calibrate.py) · [Interval check](calibrate_test.py) · [Prediction on longer trees](wait_tree.md) · [Local rule](../../SPEC.md#the-local-comparison)

## A comparison within three records

Use the [catalogue example](follow.md#three-holders-with-two-reciprocal-receipts) A,H,B = 1442341204,1442341236,1442341207 or the [complete sphere example](complete.md) 3361,3372,3363. The released signs are lower at A, upper at H, vacant at B. The contacts occur in order A–B, A–H, A–B. Count continuing records from release, waits included. Use fresh copies for each terminal reading. The fixed exterior, gate reference, sharp preparation, isolation and release are supplied. No local release is recorded by observer 0's primary journal.

First isolate each edge on its own copy and measure two probabilities after one visit. The transfer probability p counts the lower at the leaf. The odd probability o uses the complete exchange including its electric write. These are the active calibrations. Release the two contacts together in their measured order on further copies. At count two read the A–B odd sign. At count three ask only B for its charge. No intermediate look is taken in either run. The marked control copies every word on intervening records and ignores the marks.

With strict write −3 and gate reference zero the predicted probabilities and recovered waiting factor Z are

| Comparison | Odd at two | Negative at B at three | Re Z | Im Z |
|---|---:|---:|---:|---:|
| Registered | .468822 | .621198 | .996530 | −.083237 |
| Skip idle price | .489583 | .624030 | 1 | 0 |
| Mark positions | .500000 | .375075 | 0 | 0 |

No comparison at count one can distinguish the two unmarked rules here. Both electric alternatives on the waiting link are then identical. At count two each path leads to a distinct word. Both rules give equal position probabilities. The odd sign at two and the charge at three are the earliest distinctions on these respective detectors for this sharp release.

## What the four calibration numbers fix

For an isolated link let g be the positive exchange coefficient and D the diagonal price after moving the lower less its initial value, in radians per count. Use the [two-alternative calculation](../local_energy/BRANCH.md) with a short-rotation assumption 0 < w < π/2 and w² = g² + (D/2)². The data give

    q = (1−2o)/(2p) = D/(2g)
    w = arcsin √(p(1+q²))
    g = w/√(1+q²),    D = 2gq.

The two active calibrations independently return g = π/4. D on A–B is 1/12 at reference zero and 1/36 at −1. D on A–H is −1/12 for write −3 and 1/12 for write zero. These values can be recovered without assuming the absolute field baseline. They are relative prices within one charge inventory. This inversion assumes the registered additive two-alternative form, no extra spectator coupling, equal neutral charges for upper and vacancy, and consistent phases of the full exchange.

Drop the common phase per visit. Put d = D/2 and s = sin(w)/w. In order lower at A, lower at the leaf, the visit matrix is

    exp(−id) [[cos(w)+ids, igs], [igs, cos(w)−ids]].

Call its entries a,b,b,c on A–B. Let h be the top left entry on A–H and v,f the first column there for an upper and a vacancy, where D is zero. Put x = ah, y = bv, z = bf. At count two the only reached words related to each other by A–B are those with H unchanged. Their amplitudes before the waiting correction are x and y. The alternative with the lower at B has the relative factor exp(−iD) from the waiting A–B link under the registered rule. Let Z be its factor in the cross term, allowing a loss of coherence. The two other words have H changed. Of these only the one reached through z can give a lower at B after count three, with probability contribution |zc|².

## Recovering the wait and checking the charge

Write O and P for the two terminal probabilities in the table. With r = conjugate(x)y, t = conjugate(xb)yc and L = |xb|² + |yc|² + |zc|², the observer comparisons give

    1/2 − O = Re(r Z)
    (P − L)/2 = Re(t Z).

The rows (Re r, −Im r), (Re t, −Im t) have determinant |r|² g s cos(w) on A–B, greater than .031 for the four combinations tested. Hence the two readings recover both quadratures without assuming a duration or a pure phase. They give the same result for any cause of the same cross term. A single real linear reading could not recover both components for arbitrary Z in the unit disk.

An independent check uses the narrower hypothesis Z = exp(−iuD) with 0 ≤ u ≤ 2. The argument of r minus uD stays between 0 and π/2, and the argument of t minus uD between −π/2 and 0. Thus either reading alone determines u on this range. The odd sign gives u = 1 and predicts the third-count charge in the registered case. Both give zero waits under the skipped-price control. The two together recover a vanishing cross term under marking, outside this narrower hypothesis. The phase alone cannot count unrestricted full turns.

Across all four settings, skipping the wait increases the odd probability by more than .0069 and the negative probability by more than .00026. The [interval check](calibrate_test.py) allows each calibration and terminal probability to vary by 10⁻⁷ around the deposited model output. Both recovered components are within .0001 of their targets. On the restricted pure-phase branch the wait error is below .001 using the odd reading and below .05 using charge. No finite shot count or physical instrument accuracy is assumed.

This compares the local electric phase accrued during a wait to the same link's active phase gap. It supplies neither a common rest offset nor a conversion to observer 0's journal versions. The active generator and electric price assignment are declarations. The comparison tests a consequence that would differ if the waiting rule changed.

## Replay

In the research repository run

~~~sh
module=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
dir=model/candidate_laws/reciprocal_seam_v4/openwave/slice202
.venv/bin/python -B -m "$module.calibrate"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$dir/calibrate_test.py"
~~~

The [source map](calibrate.json) lists matching A,H,B triples and the hashes of their timing tables. Those tables link the [radius 7,904](long.md), [complete-sphere](complete.md) and [radius 13,952](long_13952.md) primary receipts. Shared catalogue entries occur in both radius lists. Settings absent from these lists serve as prepared controls.
