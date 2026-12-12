# How much can two groups agree on?

Two groups read different sides of the Level 202 aperture. After
their first two nonzero reports they can reconstruct **exactly the
same four numbers**. On the linear span of twelve launches, every
answer they can always give in common factors through those numbers.
A third report suffices to separate arbitrary mixtures of the four
original marks using just these two signals over time.

This solves a signal identification problem. A proposal to turn the
first two reports into sky directions fails a separate geometric
requirement for every nondegenerate choice of two temporal quadratures.

[Receiver](read.py) · [Readings and exact inverses](record.json) ·
[Independent recurrence](test_shared.py) · [Lean implications](Shared.lean)

## What each listener can calculate locally

Use the [same aperture and pulse comparison](../README.md) and
the [c3 field update](../../../../SPEC.md). On the surveyed wiring
loops 2 and 18 have no holders in common. Loop 2 includes observer 0.
Each has a side adjoining face 5 and a side adjoining face 7. There
are three equivalent contacts with 5 on loop 2. The replay checks
each independently. Prepare one unit electric circulation and zero
initial magnetic difference against parking. Read the signed difference

    rᵢ(t,e) = −Cᵢ(e) E(t,e)

at each of six sides of receiver i. All letters here denote differences
from the reference. On either unit receiver the local face update gives
Bᵢ(t)/3 = Σ_{s<t,e} rᵢ(s,e)/9. Hence on a side meeting face f,

    F_f(t) = rᵢ(t,e) − rᵢ(t−1,e) + Σ_{s<t,e′} rᵢ(s,e′)/9
           = B_f(t)/3.

This follows by taking the signed side of E(t)−E(t−1) = C B(t)/3.
It explains **why** the two reports agree. The input to each reader
consists of its own six signed records and a side correspondence.
Neither receiver reads a remote magnetic variable. The new readings
are simulated means with both release manifests and the port digest
in the receipt. Every contributing side has both incident columns
before its update in the replay.

Of the simple hexagons at depth five disjoint from both listeners,
twelve produce their first response at both on report 4. Use the
ordered pair F₅,F₇ at reports 4 and 5. The four independent launches
95, 96, 114 and 115 fix a unique linear correspondence, the identity.
The other eight agree, including 116, 133, 135 and 139. Substituting
19 for 5 on loop 18 spoils all eight checks. The smallest separation
between two of the twelve unit launches is 31/5,668,704 in maximum
norm. The calibration split is retrospective. An independent
calculation evolves face coefficients and compares their differences
directly to the two local reconstructions.

## Can they agree on more by using a nonlinear rule?

Let A and B be the two matrices of signed sides on the twelve launch
columns. Let F be the paired history, read at either group. Each row
of F lies in both row spaces by the update. Elimination over the
rationals gives these ranks.

| Local reports | A | B | Stacked | Intersection | F |
|---|---:|---:|---:|---:|---:|
| 4 | 3 | 5 | 6 | 2 | 2 |
| 4 and 5 | 7 | 9 | 12 | 4 | 4 |
| 4 through 6 | 11 | 12 | 12 | 11 | 6 |

At the first two cutoffs the shared readings span the intersection,
so ker F = ker A + ker B. If Fx = Fy, write y−x = u+v with Au = 0
and Bv = 0. Then z = x+u gives Az = Ax and Bz = By. Any two rules
agreeing for **every** input must therefore give the same answer
on x and y. [Shared.lean](Shared.lean) checks this implication
including nonlinear answers. It applies to arbitrary real mixtures
in the response space. This extension is a statement about the
linear experiment. It assumes no physical preparation of arbitrary
loads on overlapping holders. Restricted alphabets can give more
shared information, as the [81 words](../flashes.json) show.

On the four original launches alone the cumulative paired ranks
are 2, 3 and 4. The vector (0,−8843,−231,1277) is invisible **in the
paired readings** through report 5. At report 6 the receipt gives an
inverse using F₅(4), F₇(4), F₇(5), F₅(6). Signed integer mixtures
(1,−1,1,−1) and (2,1,−3,2) are replayed directly. With known quiet
prelude and exact calibration, side errors up to 10⁻¹⁰ give coefficient
errors below 0.04. A paired value uses at most two side values plus
twelve divided by nine, so the error bound is the maximum absolute
row sum of the inverse times 10/3 times the side error. The record
does not assume this precision in archived shots.

## Does a shared pair give the sky?

Consider a specific proposal using two successive samples as the
quadratures of a complex amplitude. For each of faces 5 and 7 use
z = F(5) + c F(4) with the same nonreal c. This covers every
invertible real two-sample time basis applied alike to both signals
up to common complex scale. Map the ratio z₇/z₅ to the unit sphere
by inverse stereographic projection. Arbitrary invertible complex
mixing of the two channels acts by fractional linear maps on the
ratio and preserves generalized circles. Such a direction rule
requires physical qualification. The [observer geometry theorem](../../../../../../../Lean/Geometry/CelestialSoldering.lean)
requires actual null displacements.

The [shared emission and two receptions](../incidence/README.md)
force four relay directions on a circle. Boosting the tip preserves
circles, since a plane section of null directions is the vanishing
of a linear form on their null representatives. This test needs
neither the readings at loop 15 nor a fixed angular calibration.

Divide each mark by its positive sum at report 4. The receipt gives
the ordered tuples (F₅(4), F₇(4), F₅(5), F₇(5)),

| Launch | Normalized tuple |
|---|---|
| 116 | (1, 0, 10378/1755, 1/18) |
| 133 | (0, 1, 1/45, 20/3) |
| 135 | (0, 1, 1/45, 10963/1836) |
| 139 | (0, 1, 1/45, 2323/360) |

The last three ratios are distinct and lie on the horizontal line
with imaginary part 45 Im(c). Their unique generalized circle is
that line. The first ratio is (1/18)/(10378/1755+c), whose imaginary
part has opposite sign. Thus this whole family fails in exact means.
No uniform finite error gap is claimed as Im(c) tends to zero.
Real c loses a quadrature and places every direction on a circle,
insufficient for the [nondegenerate four-flash inference](../README.md).
The exclusion leaves other detectors and event identifications open.

## Replay from the RER root

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/aperture_distance/shared
m=model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance.shared
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Shared.lean")
~~~

For the mounted replay add `--mounted` and the release observations directory.
