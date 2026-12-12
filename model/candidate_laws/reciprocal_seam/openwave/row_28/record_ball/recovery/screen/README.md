# Can observer 0 assign one sky patch to each screen address?

[Two returns per bearing](../../../horizon_response/normalization/pulse/area/bearings/README.md) give a conditional area comparison on an interior shell. The [twenty optimal labels](../../../horizon_response/normalization/pulse/area/README.md) alone yield no absolute area.

[Four booked exchanges](../ports/turn/README.md) distinguish these maps at fixed orientation. Neither shape agrees with a [homogeneous electric ruler](ruler/README.md) on the twelve finite windows tested.

**There is an exact equal-area assignment. The Collider's midpoint drawing gives a different answer.** Both cover the full angular sky once. With the midpoint rule, observer 0's triangle has **0.95196997** times the mean solid angle. The difference matters for using a single calibrated pixel as a ruler. It has no effect on the total area if that total was independently established.

[Signed counts and two sky charts](record.json) · [Reader](read.py) · [Tests](test_screen.py) · [Colour sky](../README.md)

## What the sign comparison can distinguish

Use the enrolled path k–a–b–j in the [two surveys](../../README.md). The observer keys in order are 1597151113, 1597151118 (observer 0), 1597151106 and 1597150785. Prepare the same balanced pair at a,b. At b rotate the two colours and exchange fully with a fresh first colour j. Read j. On the two results, the home records have weights 1/2 and opposite signed sums ±n/2. Both are null reports in the [recovery geometry](../README.md). Indeed the starting pair matrix is U/√2 for unitary U. If the desired orthogonal home vectors are the columns of V, choose the change U†V on the right of that matrix. The full exchange and sharp probe select one column. This realizes every unit direction n on the same path. No electric flux changes. A direction is a property of the compared reports. The four addresses alone cannot specify it.

For a test insensitive to a common rotation, park k at the direction p of vertex 0 of the common root triangle. Test odd exchange parity on k,a and record j's result on the same trial. Compare with separate sign counts at a. For the first result, the home table is (I+n·σ)/4. Contracting with the reference (I+p·σ)/2 and the [odd projector](../../README.md) gives joint probability (1−p·n)/8 per initial trial.

| Direction used to set the partner at b | Odd and first result | Odd and second result |
| --- | ---: | ---: |
| Normalized sum of the midpoint triangle's corners | 0.0548007085 | 0.1951992915 |
| Image of the planar centroid under the equal-area map | 0.0545619319 | 0.1954380681 |

The contrast **0.0002387766** is resolvable with absolute errors below 0.00011 per joint reading. Without the probe record both odd rates are exactly 1/4. These are simulated probabilities. We supplied both settings, the reference, parked comparisons, pure copies and sign detectors. This checks the distinguishing power of the instrument. Selecting a map needs an independent process that marks the direction of an address in that same frame. The absolute directions here are about 0.0027 radians apart. Neighbouring addresses on either chart are only about 10⁻⁶¹ radians apart. The latter separation was calculated with high precision and was never resolved by a sign count.

## Why midpoint refinement conflicts with equal pixels

The [Collider address chart](https://github.com/muellerberndt/large-defect-collider/blob/06ada375989049af2afddef9f89a80952e4eed2e/docs/LSS/sphere-geometry.js) repeatedly bisects spherical edges. The four resulting geodesic triangles partition each parent. For the regular icosahedron the adjacent unit vertices have dot product c = 1/√5. Two side midpoints sharing a vertex therefore have dot product q = (1+3c)/(2+2c). The middle child is equilateral. Its interior angle has cosine q/(1+q) = c, so its area on the unit sphere is

    3 arccos(1/√5) − π > π/20.

For the strict sign, the cosine of three such angles is −11/(5√5), greater than −cos(π/20) by the bound cos x ≥ 1−x²/2. Both angles compared are between π and 2π. Thus the central child receives 1.14498294 times its nominal quarter. At every subsequent level it has exactly one quarter of the descendants. Subdivision cannot repair the discrepancy. In particular, the midpoint triangles cannot all have one common proper area on a round sphere with this angular chart.

The receipt decodes all 202 child digits of the four owners and a fifth isolated address from the native base. It computes the geodesic area of each triangle with vertices a,b,c as 2 atan2(det(a,b,c), 1+a·b+b·c+c·a). The reported digits agree at 170 and 215 decimal places. This numerical check is separate from the exact first-child exclusion. The [display code](https://github.com/muellerberndt/large-defect-collider/blob/06ada375989049af2afddef9f89a80952e4eed2e/docs/LSS/sphere-geometry.js) deliberately uses a common anchor at Level 202 in ordinary precision.

## A continuous map that does preserve area

Keep the same root vertices, faces, child addresses, common edges and seam incidence. Use straight midpoint subdivision on each planar root triangle. Split the triangle into three sectors by joining its centre to the vertices. A point in one sector lies a fraction t of the way from the centre to the side, at edge fraction s from one vertex to the other. Within that sector normalized planar area is d(t²) ds.

On the unit sphere use the face centre as pole. Measure azimuth θ from the side midpoint toward the second endpoint, from −π/3 to π/3. Let a be the dot product of the pole and that side midpoint. The bounding great circle has polar angle ρₑ satisfying

    cos ρₑ(θ) = a cos θ / √(1 − a² sin² θ).
    H(θ) = θ − asin(a sin θ),      H′(θ) = 1 − cos ρₑ(θ).

The first equation follows by intersecting the plane through the origin and that side with the radial plane at θ. Integrating the polar area element gives the second. The sector has area π/15 by symmetry, so H(π/3) = π/30. Assign the point by

    H(θ) = (2s−1)π/30,       1−cos ρ = t² (1−cos ρₑ(θ)).

Strict increase determines θ uniquely. For that θ the radial equation is strictly increasing from the pole to the side. The pole is a single point in both charts. The two sectors incident to a centre-to-vertex segment agree along it since they use the same t and terminal radius. Adjacent faces use the same side parameter or its reversal, and H is odd. Thus the maps glue to a one-to-one cover of the entire sphere. For disjoint addresses on shared boundaries use the least incident address.

The spherical area element becomes (π/15) d(t²) ds. Every planar descendant at level L therefore maps to solid angle 4π/(20·4ᴸ). The [c2 weight](../../../../../SPEC.md) also agrees in fractions if each owner gives one third of its planar triangle to each corner. Joining regions across declined contacts adds the assigned shares. This is a constructive extension of the full geometric screen to the sign sky, with curved interior cell edges. The c2 weights alone do not select the extension. Even with equal areas, an area-preserving motion supported inside a root triangle can change the directions.

Coverage by address is distinct from coverage by messages. For example, both surveys of [1597171742](../../../simpler_route/isolated_owner/README.md) have three declined contacts. Its positive share cannot be a tag delivered to observer 0 by fixed-enrolment sharp renewal. The geometric partition still assigns it a region. An agreed collective reading would need its own test.

## What a proper ruler would fix

On a round physical section of radius R with this angular identification, a measured proper patch area A and independently known solid angle Ω give R² = A/Ω. On the [vacuum branch](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean), Λ = 3Ω/A. **One** proper-area reading on that same section suffices. The equal-area construction permits using any single pixel or a known collection. For a pixel of [calibrated area](../../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) P★ℓP² it would give Λ = 12π/(20·4²⁰² P★ℓP²). The displayed P★ is a supplied calibration.

Both angular constructions and every sign probability above survive replacing R by any positive multiple. The archive establishes neither the direction assigned by the putative physical horizon nor a proper transverse ruler on it. The missing comparison is the proper area of an independently marked patch on the same round physical null surface. No loss of coverage or angular conversion here determines the astronomical vacuum rate.

## Replay

Run from RER. The archive check uses both manifests in the receipt for release `20261203-electric-seams-v1`, both geometry digests, the enrolled comparison and the isolated star. Omit `--mounted` and its argument for the portable replay.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.screen
python3 -B -m "$p.read" --mounted "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/screen
~~~
