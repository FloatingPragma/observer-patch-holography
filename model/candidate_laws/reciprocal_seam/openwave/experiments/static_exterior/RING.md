# Can two releases with the same measured inertia go opposite ways?

**Yes.** On the six sites 14, 15, 12, 1, 3 and 2 at face 4, the observers agree on the charge, the occupation of every owner, zero initial currents and the entire mean change of kinetic energy under every local phase kick. They still predict three different accelerations. Each comparison releases the tag without selecting its destination or conditioning on a final field reading.

| Preparation of a lower weak tag | Radial mobility | Inward acceleration |
|---|---:|---:|
| Lowest kinetic energy at fixed occupation | 0.16303498 | +0.0000556117 |
| Mixture of equal and alternating phases | 0.08151749 | +0.0000556117 |
| Balanced opposite travelling phases | 0.08151749 | −0.0000278059 |
| One third of the second preparation and two thirds of the third | 0.08151749 | 0 |

These are the initial derivatives along the local developed radial axis in pitch and exchange exposure units. The first and second rows have different mobilities. The **last three** agree on the complete work test. The calculation uses the [measured one-hop and two-hop costs](../../row_26/vacuum_release/cone/measurements.json) on the fully enrolled sphere, release 20261203-electric-seams-v1, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The energy, propagation and orientation conventions are those of the [cone release](../../row_26/vacuum_release/cone/README.md). Changing a geometric depth assignment can also move a neutral centroid. Scope the result to that local radial projection.

## What the recoil comparison misses

Prepare uniform amplitude on the six addresses in cyclic order. A character of index $k$ advances phase by $k\pi/3$ per address. Pair the two senses equally. Write $A,B,C,D$ for the probabilities of $0,\pm1,\pm2,3$ respectively, including both senses in a group. These are exactly the cyclic mixtures with real correlations: a circulant correlation matrix is diagonal in the six characters, positivity gives nonnegative weights, reality equates conjugate weights and its trace is one. The one-step and two-step correlations relative to equal phase are
$$
 x=A+B/2-C/2-D,\qquad y=A-B/2-C/2+D .
$$

On link $j-1$ to $j$, let $F_j$ be the measured one-hop visibility. The part of the mean exchange energy that depends on six imposed phases is
$$
 -\frac{x}{6}\sum_j F_j\cos(\phi_j-\phi_{j-1}) .
$$
A momentum kick along the local radius sets $\phi_j$ proportional to projected position. Its energy curvature is the mobility. The work scan measures $x$. It has no dependence on $y$. The branch out of the ring sees no occupied launch site at its far end.

At the initial instant the diagonal contributions to acceleration cancel on each regular three-way junction. For the two paths into the middle site $j$, write $X_j$ for the outward projection and $F^{(2)}_j$ for the visibility of the two-step difference. The inward acceleration is
$$
 a=\frac{y}{12}\sum_j (X_{j-1}+X_{j+1}-2X_j)F^{(2)}_j .
$$
The geometry and the visibilities can be anisotropic. The sign control scales every term individually. A mixture with $A=3/4,D=1/4$ and a preparation with $B=1$ both give $x=1/2$. They give $y=1$ and $-1/2$. Mixing them in proportions one and two gives $y=0$. [Independent recalculation on 114 banks](ring.py) · [Representative readouts](ring.json)

## The sharp range and a way to remove the ambiguity

For $0\le x\le1$ the range is $\max(-1/2,3x-2)\le y\le1$. The bounds follow by substitution. Mixing groups $A,D$ attains the upper bound. Below $1/2$, mix $B,C$ for the lower bound. Above $1/2$, mix $A,B$. Convex mixtures fill the interval. [Lean inequalities and endpoint witnesses](Ring.lean)

This comparison does **not** reverse the minimum-energy packet at the same work. At fixed uniform occupations all six positive visibilities force $x=1$ at minimum energy. Only the equal-phase packet remains in this family. Already $x>2/3$ forces the sign of its release. A second-step interference reading or the minimum-work preparation therefore removes the particular ambiguity. The charged packets still differ in strength, and a mobile neutral vacancy has finite mobility but zero initial acceleration in this projection. The response of the cold packet is evidence about its coupling to the field at this defect. Identifying it as a universal response to the weighed mass requires a separate test.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.static_exterior.ring --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/static_exterior/Ring.lean)
~~~
