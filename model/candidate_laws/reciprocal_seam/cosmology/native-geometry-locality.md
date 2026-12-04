# What the native sphere looks like in a local comparison

The complete native carrier is a sphere. Its **wired** local comparisons usually have the same topology as an infinite honeycomb, but the sphere contains twelve exceptional corner neighbourhoods. An edge drawn between two root-face charts is not itself a curvature defect. The replay separates these two cases using archived two-sided neighbour addresses rather than geometric appearance.

## Why there are twelve

Each native owner occupies a leaf triangle in a fourfold refinement of an icosahedron. The three owner links correspond to the three sides of the triangle. At an original icosahedron vertex, five triangles meet. Subdividing preserves that vertex’s valence, since one child of each incident triangle still meets it. Each new edge midpoint is incident on three child triangles on each side of the old edge, so its valence is six. Thus the dual owner chart has exactly **twelve pentagonal faces** and otherwise hexagonal faces. They are not twelve seam links. The count can also be checked from Euler’s identity `Σ_v (6 − deg v) = 12` on a sphere triangulated without boundary.

The original atlas has **30 edges between root faces**, each of which splits into `2^L` wired crossings at level `L`. Reflecting an equilateral chart across an ordinary side unfolds two chart pieces into the same triangular tiling. In that piecewise-equilateral chart the corner deficits are each `π/3`, while a seam in the interior of an original side has no deficit. These are chart-topology and chart-metric statements, not physical curvature measured by an observer.

## Recorded controls

On complete Levels 8, 10 and 13, the release’s neighbour tables reproduce the same twelve five-link corner loops under recursive native addressing. On each sphere we compare three declared locations at the same wiring scale.

| Native location | Exact radius-eight rooted honeycomb control | What witnesses the distinction |
| --- | --- | --- |
| Owner 0, at a root vertex | Fails | The receiver neighbourhood contains a five-link circuit, impossible in the bipartite honeycomb. |
| Near the midpoint of an original root edge | Passes | The neighbourhood crosses a root-face label at the first hop and is still isomorphic as a rooted wired graph. |
| Inside an original root face | Passes | The neighbourhood remains in that root face. |

Through radius 96, the midpoint and interior also match every intact honeycomb shell count, for **13,969** distinct owners in each ball. The owner-zero ball reaches just **11,713** in each of the three complete spheres. This contrast uses every wired link. It does not condition on contacts or on the native material outcome.

At Level 202 the nominated central receiver lies in root face 1 and in a smaller aligned chart of the last 16 child digits. Relative to this smaller chart its exact unfolded centroid numerators are (21,113, 112,658, 62,837) with denominator `3 × 2^16 = 196,608`. Adjacent leaf triangles inside a chart share two vertices. Their centroid difference is one-third of the difference of their remaining lattice vertices. Each numerator therefore changes by at most two per hop, and a boundary-touching leaf has that boundary’s numerator equal to one. Reaching the first crossing must take at least (lceil(21{,}113-1)/2
ceil+1=10{,}557) native hops. The full buffered neighbourhood stops after 8,000, and the certified central journal stops at 7,904. Thus this entire cut stays in the smaller chart and cannot sample any of the twelve original corner defects. The bounded wired replay also checks an exact radius-eight honeycomb isomorphism and every shell census out to radius 96.

This geometric comparison says which wired paths could exist. Enrollment can close an ordinary link, and a ballot decides when two enrolled stations compare. Neither is included in the wired count. The 7,904 versions use an enrolled path and do not certify the real-time evolution of material or propagation within a physically calibrated space.

## What extrapolates, and under which premise?

There is a finite estimate for how many probes can meet such a defect. Write `n = 2^L`. If a wired radius-`r` owner ball leaves its root face, some barycentric numerator of its centre was at most `2r − 1`. The largest difference from that centroid numerator anywhere in its leaf is at most two. The entire leaf then lies within a strip of barycentric width `α = (2r + 1)/(3n)` along an original side. The area fraction of one strip in the unfolded root triangle is `1 − (1 − α)^2 ≤ 2α` for `0 ≤ α ≤ 1`. All leaves have the same area in this chart. Counting the three strips therefore bounds the fraction of those centre addresses by `min(1, (4r + 2)/2^L)`. This even counts harmless root chart crossings. An independent degree-three bound gives at most `60[1 + 3(2^r − 1)]` owners within `r` hops of any of the twelve pentagonal faces.

For a uniformly selected owner, the ordinary chart covers its native probe with probability tending to one at fixed `r`, or more generally if `r/2^L` tends to zero. This sampling statement has no random material premise and uses no physical area. It does not cover probes scaled to the sphere or arbitrary selected centres. In particular, owner 0 lies at a pentagon on **every** level. Setting the same name at each level is not a uniform owner sample.

To move from wire topology to homogeneous material readings requires the same local laws and mark distributions for the probe actually used. Sharp primary material readings can be compared when the observer dependencies, initial loads, enrolments and ballot order agree. Sharp primary electric comparisons also carry the local electric draw or measured charge outcome. Transport, longer field propagation, calibrated geometry and any physical density require their own premises on the measured region. Similarity between one neighbourhood and an ordinary honeycomb does not prove isotropic spatial expansion, a homogeneous universe at horizon scale, or a CMB spectrum.

[Exact topology checks and input hashes](native-geometry-locality.json)

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m model.candidate_laws.reciprocal_seam.cosmology.native_geometry_locality "$archive" --verify
```
