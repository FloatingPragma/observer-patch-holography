# A local kick predicts the magnetic shell reading

**Two local work readings predict a positive change in the pooled magnetic shell statistic when the source moves from its lowest to its highest colour-uniform mode.** The coefficient comes from the [magnetic survey](../dual/NOTE.md). The same test distinguishes two stationary preparations with equal mean work.

[One bit and two correlated bits](ENTROPY.md) give a shorter test.
On the three uniform modes a single ordinary exchange parity suffices.
The pooled entropy of both bits varies even at fixed magnetic response.
The [three-radius identity](../Cold.lean) tests the proposed stress
calibration independently of the unknown interior second moment.

## What the source owners measure

Use the [90-word isolated preparation](../../clock_pair/shield/band/NOTE.md) on the regular chart, including the compensating stocks, minimum fields and c5 reference. On matched copies A measures the sum of all incident odd probabilities, in unit-gap exposure units. All loads agree. Before reading apply a calibrated phase $e^{ik\cdot P}$, with $P=\sum_i Q_i x_i$ the electric dipole in thirds times face pitches. This can be imposed at preparation by a local phase for each charge. No address is read before the comparison. Since each word is neutral, translating the origin leaves $P$ unchanged. The [replay](measure.py) checks a shift by $(19,-37)$.

Write $W(k)$ for the resulting work and $C=\operatorname{tr}\nabla_k^2W(0)$. Each matrix element between words picks up the phase of their dipole difference. A hop that leaves charge unchanged contributes zero curvature. A retained charge-changing hop exchanges a lower and a colour across a bond of length $1/\sqrt3$, giving squared dipole change $16/3$. Departures have no opening coherence. All charge-changing hops in the component use two parallel bonds. Thus the signed off-diagonal work $D$ on those bonds satisfies the exact identity
$$
 D=-3C/16=\tfrac12[W(0)-W((\pi\sqrt3/4)\hat d)],
$$
where $\hat d$ is the unit **owner** bond direction in that preparation. The second kick reverses both hops. Additive work references cancel. A measurement error at most $e$ per setting gives error at most $e$ in $D$. The two-bond operator joins three charge sectors in chains with off-diagonals $-F/2$, so $|D|\le F/\sqrt2$ for any opening in this component.

## Why the local sign carries over

Drive all contacts weakly on fresh, **unkicked** copies with the same smooth schedule. Use real preparations and average the six rotations equally. On tracing the source at first order only opening pairs differing by a single exchange contribute. A pair connected by a zero write gives no magnetic response. The two charged exchanges have equal isolated prices between their endpoints by the [electrical proof](../../clock_pair/shield/PROOF.md). Each therefore enters the transverse variance response with its signed work. In particular a balanced odd-minus-even pair has $D$ contrast $+F$ and is the positive calibration of the magnetic survey.

For the registered late windows and bounded source offsets, the leading shell length per rate for a contrast is
$$
 \delta\mu = \frac{4^4\pi K^2}{8c(-\log F)}
 \left(1-\frac8{3\pi}\right)\Delta D
 = 0.00401341765\,(-3\Delta C/16).
$$
Here $F=0.9605141776$ is the charge-four blank. The length uses the regular-chart range limit of the pooled survey with its provisional second tangent. A displacement of the radial origin adding a constant divided by range to the tangent cancels from this shell statistic. [Tests](test_source.py) check that cancellation and the first bond against the independent survey.

For the finite comparison the second bond starts one face pitch along the next lattice direction. The code propagates each offset and orientation separately before combining the two measured work contributions. These are predicted means on radii 42 through 55.

| Higher reading minus reference | $\Delta W(0)$ | $\Delta D$ | Leading shell | Record 334 | Record 392 |
|---|---:|---:|---:|---:|---:|
| Highest minus lowest uniform mode | 1.686765 | 1.093914 | 0.00439033 | 0.00439271 | 0.00439270 |
| Endpoint mixture minus middle mode | 0 | 0.324264 | 0.00130141 | 0.00130211 | 0.00130211 |

## When does increasing work increase the reading?

For the three colour-uniform eigenmodes put $s=\sqrt{1+2F^2}$. Their projected energies are $(33-s)/2,17,(33+s)/2$ and their signed works are $-F^2/s,0,F^2/s$. These follow by diagonalizing the three-sector matrix, or taking $F\partial_F$ of the eigenvalues. For any shift of probability upward in this ordering,
$$
 (1-1/s)\Delta W\le\Delta D\le(1+1/s)\Delta W .
$$
The endpoint mixture assigning $(1+1/s)/2$ to the highest and the rest to the lowest has mean 17 and $D=F^2/s^2$. [Lean implications upward and sameMean](../Cold.lean) check both scalar conclusions with $h=1/s$.

Across the entire component the [numerical spectrum](readings.json) has 72 distinct projected energies at the blank calibration, grouped within $10^{-8}$. The restriction of $D$ to each energy space has spread below $10^{-11}$. Thus a full projected energy histogram fixes this reading for stationary mixtures at the tested precision. The first excitation already lowers $D$ from $-0.54696$ to $-0.56532$. The upward bound is specific to the uniform modes. This predicts a pooled magnetic statistic, with no identification of proper mass, a local gravitational field or acceleration.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source
python3 -B -W error -m "$p.measure" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
