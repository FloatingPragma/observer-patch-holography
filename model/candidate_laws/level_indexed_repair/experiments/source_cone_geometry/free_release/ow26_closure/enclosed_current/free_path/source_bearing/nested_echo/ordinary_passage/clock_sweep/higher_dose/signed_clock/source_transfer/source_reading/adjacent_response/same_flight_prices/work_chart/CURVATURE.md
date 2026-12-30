# Can the purchased ranges fit a round three-dimensional chart?

Five receivers on the 97-source preparation admit a spherical chart on each of the three work rulers. Adding receiver 25 excludes every round three-sphere and flat three-dimensional chart on that ruler. The comparison treats the square roots of the measured work prices as exact shortest-geodesic distances in one unit. It does not measure a spacetime curvature.

| Bid | Certified interval containing a five-receiver fit, in inverse squared work units | Low-curvature cutoff | Upper bound for six-receiver test at and above the cutoff |
|---:|---:|---:|---:|
| 6 | (3.134675820, 3.134675823) | 3.00 | −14.811 |
| 12 | (3.146603288, 3.146603292) | 3.05 | −11.436 |
| 24 | (3.282015070, 3.282015074) | 3.18 | −17.437 |

**How the certificate works.** At positive sectional curvature κ the unit vectors for points on a round three-sphere have Gram entries $C_{ij}=\cos\sqrt{\kappa D_{ij}}$, where $D$ is the squared work range. A realization requires $\kappa D_{ij}\le\pi^2$ and a positive semidefinite Gram matrix of rank at most four. These conditions also suffice by factoring the Gram matrix and scaling the unit vectors by $1/\sqrt{\kappa}$.

For sites 5, 7, 18, 35, 52, eliminate the row and column of site 5. The Schur complement divided by κ has entries $F_{5i}+F_{5j}-F_{ij}-\kappa F_{5i}F_{5j}$, with $F_{ij}=(1-\cos\sqrt{\kappa D_{ij}})/\kappa$ and $F_{ij}(0)=D_{ij}/2$. At zero this is the Euclidean Gram matrix based at 5. Rational interval bounds prove that the four-by-four matrix is positive definite from zero through the stated cutoff. Four independent spatial directions are then necessary. In each reported fit interval its leading three-by-three block stays positive definite and its determinant changes sign. Continuity gives a positive semidefinite rank-three reduced matrix, hence a rank-four spherical Gram. The bracket establishes existence.

For sites 25, 7, 18, 35, 52, the quadratic form of $C$ on the respective vectors $(7,3,3,3,5)$, $(7,4,3,3,5)$ and $(7,4,3,3,4)$ is already negative at the cutoff. All weights are positive and each off-diagonal cosine decreases throughout the allowable shortest-arc domain. These five receivers therefore exclude even a higher-dimensional round sphere above the cutoff. Together the two overlapping tests cover all nonnegative curvatures for the six observers.

The [reader](curvature.py) decodes pair prices from the [signed bid books](../books.json.gz). It bounds $F$ by alternating Taylor sums and uses $|F'|\le D^2/24$, obtained by differentiating $\int_0^{\sqrt D}(\sqrt D-t)\cos(t\sqrt{\kappa})\,dt$ and using $|\sin x|\le |x|$. It bounds each reduced entry on the whole interval, subtracts or adds the row-sum error on the diagonal and tests the resulting matrices by exact rational elimination. Run `python3 -IBS curvature.py`. A [hyperbolic comparison](HYPERBOLIC.md) tests the remaining constant-curvature case. The physical calibration of these prices and their interpretation on a common spatial slice remain open.
