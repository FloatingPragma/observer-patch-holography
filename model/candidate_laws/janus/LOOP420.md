# Can six observers resolve one moving zero?

**On loop 420 the Janus detector has one continuous zero at every interpolation fraction in two specified classes. Its four sampled locations are distinct.** This strengthens the [connected component result](https://github.com/muellerberndt/universes/blob/87b96c62443935c1b308e672b4bda3e560129422/CORE.md) for a narrower set of reconstructions. The wider result leaves branching open. Janus is the reference candidate and the final law remains open.

[Commands and certificate](records/loop420.json) · [Calculation](fields/loop420.py) · [Tests](test_loop420.py) · [Collider replay](winding.mjs)

## 1 · Which records?

The six homes in order are 101, 103, 102, 108, 111 and 109. The [Collider kernel](https://github.com/muellerberndt/large-defect-collider/tree/760dc06ff4b0fba1fa78df36c6a0481dc302b5aa/docs/kernel) settled the complete Level 3 sphere of 1,280 homes at seed 321. This is the extension beyond the two native OPH sizes. The replay verifies the opening, every page and the full delivery file against the [released manifest](https://github.com/muellerberndt/universes/blob/87b96c62443935c1b308e672b4bda3e560129422/data/manifest.json) for `sphere-L3-every-journal`. The journal SHA-256 is `f075d812d6ad4c7126653ae4259221ae477593d55dc6fd940df9e3474f37743c`.

Each home sums the two sets of signed commands of the authors whose seals have arrived, counting each author once. The reader uses only delivered pages after the run. The opening is checked for provenance. Use the [same quadratic detector](PAIR.md#the-detector) and compare equal local versions from each home's seal at v4. The six windings from v6 through v11 are $+1,-1,-1,-1,-1,+1$. Every contact on the three intervening intervals v7 to v10 passes the [boundary hull test](PAIR.md#what-persists-between-readings). The original search selected this loop after looking at the journals.

## 2a · What the detector predicts between readings

At each sampled version use a convex hexagon with the homes in order. Interpolate the two command vectors affinely on triangles with no new vertices. Apply the detector **after** interpolation. The following two classes are separate.

### A fixed triangulation with unequal progress

Use any one of the fourteen triangulations on any fixed strictly convex hexagon. For each step let each home interpolate its commands continuously between its two readings. The fractions start together at zero, end together at one and stay in the unit interval. Between them they can differ. The bounds below are sufficient upper bounds on maximum minus minimum fraction at each comparison.

| Step | Allowed difference | Strictly negative orientation at every possible zero |
| --- | ---: | --- |
| 7 to 8 | 1/32 | All 20 triangles |
| 8 to 9 | 1/128 | All 20 triangles |
| 9 to 10 | 1/8 | All 20 triangles |

The three steps can therefore use a common allowance of $1/128$. These are certified tolerances of the interpolation. They give no calibration of a clock. Larger tolerances can require finer bounds. With unrestricted progress, 20 of the 64 ways to use v7 or v8 independently at each vertex give one negative zero on some triangulations and two negative and one positive on others. The other 44 selections and all 64 on each subsequent step give one negative zero throughout the list of triangulations. This comparison checks the endpoint choices only.

**Certificate.** Divide the interval into $n$ equal bins with $n$ the denominator in the table. If the largest fraction falls in a bin, every fraction lies in that bin or the preceding one. For efficiency the computation tests consecutive bins together, bisecting where needed. For each triangle this gives independent intervals for its three vertex commands. Take the eight extreme triangles. Every actual triangle is their convex combination with the same weights at corresponding vertices.

Write $B$ for the polar form. At a fixed argument $x$ the orientation test on triangle $p,q,r$ uses

$$
\det(B(x,q-p),B(x,r-p)).
$$

This determinant is affine in each vertex separately. The quadratic term in $p$ cancels. It suffices to check the extremes for each fixed $x$. To cover all possible $x$, take the convex hull of all extreme vertices, pairing every first derivative column with every second column for each extreme triangle. If all determinants are negative, zeros can have only negative orientation. Alternatively exclude zero by the common sign of one detector component on the polar values of every pair of vertices. Apply these tests recursively to corresponding midpoint subtriangles. Their vertices are affine functions of the three interpolation fractions, so convex enclosure still applies. For the determinant, subdivision changes the two side vectors by the same fixed orientation-preserving linear combination in every extreme triangle. Its sign agrees with that for the parent at the same $x$.

### A different triangulation at each sample

Use a regular hexagon or any fixed affine image. For each of the four versions independently choose a triangulation. At a point in the chart interpolate linearly **between the two sampled command fields**, using a common fraction. This gives $14^4=38{,}416$ sequences.

Intersect every possible earlier triangle with every possible later one by rational half-plane clipping. Each intersection inherits two affine fields. Divide positive-area intersections into triangles. The [area and barycentric checks](test_loop420.py) cover all 196 pairs of triangulations. In total 352 triangles from the intersections suffice per step. On each, clear denominators by one common positive multiplier for both layers. The [prism test](WINDING.md#how-to-verify-the-interval) proves negative orientation wherever a zero is possible. Its three certificates have 7,378, 19,888 and 4,821 terminal regions. No fraction grid is used.

### Why there is exactly one continuous location

In either class the boundary avoids zero by the convex hull test. Its degree stays $-1$. Every zero is interior and has negative local degree. Inside a triangle this follows from the derivative. At a seam or internal vertex, all incident affine pieces followed by the detector have nonsingular derivatives of negative orientation there. On a sufficiently small circle their first-order terms fit together, never vanish and turn strictly clockwise on each arc. The quadratic remainder is uniformly smaller than the linear term for a sufficiently small circle. The zero is isolated and its local degree is a strictly negative integer. This includes intersections of diagonals in the two triangulations.

The zero set on each slice is compact. Its local degrees sum to $-1$, so there is exactly one zero. For any converging sequence of admissible fraction vectors, every accumulation point of the locations is a zero at the limiting fraction by continuity. Uniqueness forces the entire sequence to converge. This gives a continuous path in the comparison chart.

## 2b · What locations can the homes distinguish?

Use the chart vertices $(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)$ in loop order. The regular hexagon of side one has coordinates $(x/2,\sqrt3\,y/2)$. In each of the twenty possible triangles at each sample, the exact [zero counter](fields/winding.py) gives zero or one negative zero. For each occupied triangle descend twelve midpoint subdivisions, retaining the unique occupied child. Require all counting contours to be clear. Each triangulation contains one occupied triangle. These enclosures include every possible sampled location.

* Even allowing different triangulations at the two samples, the squared separations in units of $(1/8192)^2$ are at least 198175, 157627, 67392, 2033356, 516387 and 1393 for pairs $(7,8),(7,9),(7,10),(8,9),(8,10),(9,10)$ respectively. The calculation minimizes the weighted squared gap between enclosing rectangles.
* From v8 to v9 the horizontal coordinate toward home 101 increases by at least $791/8192$ of the side. The chosen chart fixes this direction.
* With **one fixed triangulation**, distinctness alone carries to any strictly convex realization. Mapping corresponding triangles affinely gives a homeomorphism that preserves the interpolated command values. The numerical distances belong to the regular chart.

The homes can infer a displacement of the detector zero within the specified reconstructions. They cannot infer a physical speed, a freely moving particle, a species or a rest energy from this calculation. The changes in the records come from delivery of previously written pages.

## Replay

From the repository root with the pinned Collider directory and the model dependencies, run

~~~sh
node model/candidate_laws/janus/winding.mjs /path/to/large-defect-collider/docs/kernel
python -m model.candidate_laws.janus.fields.loop420
python -m pytest -q model/candidate_laws/janus/test_loop420.py
~~~

The record gives the 36 pairs of signed bin sums, terminal region counts and location bounds. The six-bit selection mask uses the first home as the least significant bit and one for the later version. The staggered counts follow increasing triples of indices in loop order.
