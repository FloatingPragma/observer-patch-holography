# Which area can two homes agree on?

**The paired survey fixes a tetrahedron of volume .288675 and boundary area 3.554926 in its Euclidean reconstruction.** The two projected areas alone miss a change at fixed volume. Even granting all 70,668 recovered ranges as physical geodesic lengths leaves both signs of a smooth ball's area response possible at exactly fixed proper volume.

[Survey input](screen_inputs.py) · [Calculation](screen_area.py) · [Receipt](screen_area.json) · [Independent checks](test_screen_area.py) · [Gravity question](../GRAVITY.md)

## 2b · The shared finite comparison

Use the Level 202 radius 3,000 registration, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. For 11,778 bookings match five references and the reversed fifth. The two independent planar scalar responses are calculated at the registered sightings. The archive supplies no field clicks or change in a weighed source.

* Home 1597151118 uses the first complex ratio z with the common appointment and width calibration. Let s be the reciprocal coincident ratio minus one, here −1+2i. Under the [product rule](ScreenPair.lean), w=(z⁻²−1)/s gives the mean squared range in width units as Re(w)/Im(w)−1/2. Use the distance from report 0 to 1631 as unit.
* Home 1597151106 uses signed electric arrivals, the three signed route counts (u,v,w) at each destination and the supplied port calibration. The three unit port vectors have off-diagonal Gram entries −1/√5. In units of the first two ports' separation, the two planar coordinates are (u+v−2w)/√12 and (u−v)/2. Within a pair the first is common. Use the second coordinate's mean and positive half difference as Y and Z. Reverse Z only at the extra reference. The replay checks u+v+w=1 and the exact half-integer lattice in axes of lengths √3,1,1 relative to report 0.

The two tables agree to less than 7 × 10⁻⁸ in squared range on the rounded inputs. This is a replay tolerance. In the signed frame the first four references 0,2388,1631,977 are O=(0,0,0), X=(−√3,0,0), Y=(0,−1,0), Z=(0,0,1). The volume is √3/6 and the face areas sum to (1+2√3+√7)/2. These follow from the six distances assuming flat faces in the common Euclidean chart.

**Control.** For a triangle of oriented area vector n, its two planar images at (x,y±z) have signed areas n_z∓n_y. The face OYZ has area 1/2 and both images vanish. Apply y→y+t x. This preserves volume and every projected area on both planes by unit determinant. The paired boundary area becomes

    [1 + √3 + √(3+3t²) + √(6+(1−√3 t)²)] / 2.

Its slope is −√3/(2√7). The range XY already detects this alternative since its square is 3+(1−√3 t)². Thus retaining the ranges improves on area totals. This shear changes the calibrated data.

## Even the full finite table misses a smooth variation

Now grant all paired lengths, including the reversal, the interpretation of spatial geodesic distances. Ask for the area of the geodesic sphere of radius one around O. The following comparison keeps those lengths fixed. It allows smooth geometry between stations, without imposing a global flat metric, symmetry or a field equation.

1. The unit vector p=(18√3,19,6)/37 has squared distance at least 63/120472 from every surveyed segment, hence clearance above .022. The nearest segment joins 5690 to 0. The calculation clamps the projection to each segment, checks the .022 bound by integer cross multiplication and includes zero lengths. Every segment is shorter than 42.
2. In polar coordinates r,ω about O put δ=1/200. Let φ(s)=exp(−s²/(1−s²)) on |s|<1 and zero elsewhere. Set B(ω)=φ(|ω−p|/δ) and r²f(r)=d[(r−1)φ((r−1)/δ)]/dr, with f zero near the origin. Consider the spatial metric

       dr² + r² [1+t B(ω) f(r)] dΩ².

   Its change lies within .01 of p. With y=s²/(1−s²), the differentiated bump is exp(−y)[1−2y(1+y)]. Hence |f|≤(1+2/e+8/e²)/(1−δ)²<3.
3. Every original segment remains unchanged. A curve touching the changed region has Euclidean length at least √(L²+4·.012²) for endpoints distance L apart. Split it at a touched point and minimize the broken length at perpendicular projection onto the midpoint. For projection outside the segment even .012+√(L²+.012²) suffices. The new squared length is at least 1−3|t| times the old one, so for |t|≤10⁻⁷ this detour still exceeds L, even at L=42.
4. Radial length is unchanged and every curve costs at least its radial variation. Thus r is still proper radius. The volume element is r²(1+t Bf) dr dΩ. Its change integrates to zero through r=1 on **each** direction. Yet f(1)=1, so the area changes by exactly t∫B dΩ, with coefficient about .0000317. The opposite sign and the zero change are equally compatible with these distances.

A local tangential ruler at p would change by the factor √(1+t), while a radial ruler there would stay fixed. That is an extra comparison. This counterexample concerns the finite range interpretation. It makes no assertion that a field propagating in this altered metric would have the same complete wave kernel. A theory tying propagation to the intervening geometry, a refinement bound or an independent area measurement on the same weighed source could restrict the alternatives. No gravitational strength follows.

From the repository root run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.screen_area`.
