# A boundary reading for the squared-step walk

**2a · Observer comparison.** Count every entry in a stationary survey. The two boundary reports needed per excursion are the radius just **after entry** and the radius just **after first exit**. Sum the gain in squared radius. On matched copies count the squared lengths of all steps between those reports. The two totals give distinct measurements. Both are computable even when the underlying clock is a list of local appointments and the successive transitions are not reversible.

**2b · What would identify area.** For a walk calibrated to the spatial Laplacian on a proper rest slice, the first total measures twice radius times area and the second measures six times volume, with the same conversion. Exact zero drift on a Euclidean chart makes these totals equal. That flat relation by itself misses the first curvature correction. On the [v5 experiment](current.py) the two totals do respond differently, but **no common gain** converts their variations to the leading smooth small-ball law at three receivers. [Results](result.json) · [Checks](test_current.py)

## Boundary identity

Let a marked walk have finite transition probabilities $P_{ij}$ and stationary exposures $m_i$, with $\sum_i m_i P_{ij}=m_j$. Include the local opening within the repeated list in the index when needed. Choose interior $B$ by a radius comparison, let $K=P_{BB}$, and require eventual exit. Inject the measured entrance flux $\nu_j=\sum_{i\notin B}m_iP_{ij}$ at inside home $j$. Do **not** renormalize it to one. Equivalently launch the outside exposures and give every failed entry zero weight. At the first outside reading $\tau$ after entry at $X_0$ define
$$
 G=\sum_j\nu_j\,\mathbb E_j[r(X_\tau)^2-r(j)^2],\qquad
 L=\sum_j\nu_j\,\mathbb E_j\sum_{k<\tau} d(X_k,X_{k+1})^2 .
$$

**Proof.** The exposure row of all interior visits is $\nu(I-K)^{-1}=m_B$ since $\nu=m_B(I-K)$. Telescope the first reading and sum the second. Thus
$$
 (G,L)=\sum_{i\in B,j}m_iP_{ij}\big(r_j^2-r_i^2,\ d_{ij}^2\big).
$$
The exit step is included and the entrance step excluded. The boundary reader needs no interior position record beyond the same monitoring that defines the walk. A silent path would change that experiment. For reversible traffic, interior edges cancel from $G$. They contribute **twice** to $L$. The same cancellation holds for symmetric aggregate flows over a list. If all arrivals are at radius $R$, each entering squared-radius deficit divided by $2R$ is exactly the ball weight. Overshoots are measured here.

On a Euclidean realization with origin at the centre,
$$
 G-L=2\sum_{i\in B}m_i\,x_i\cdot\mathbb E_i[\Delta x] .
$$
A zero-drift walk has zero difference even with overshoot. This is a direct check on using the exact flat walk for the curvature variation.

## Independent geometric calibration

Let $v_i$ be proper volume weights including the sharing between openings at a home. On a smooth rest ball before the cut locus, a sufficient calibration is that one factor $b$ makes the local weighted averages of $d_{ij}^2$ and $f_j-f_i$ equal to $6v_i$ and $v_i\Delta f(i)$, respectively, to controlled errors, with $f=r^2$. This follows to leading order for small proper steps with zero first moment **in local normal coordinates at the departure point**, isotropic covariance $2v_i I/(b m_i)$ and controlled third moments. A global zero-drift fit in the coordinates of the ball centre is a stronger and different requirement. Neither proper step lengths nor the proper volume weights come from appointment numbers.

Sum the local tests, including a quadrature error on the ball. The divergence theorem gives $\int_B\Delta r^2\,dV=2RA$ since the outward radial derivative at the rim is $2R$. Hence the independently surveyed quantities are
$$
 V_* = bL/6,\qquad A_* = bG/(2R).
$$
A bound $e_L$ on the summed absolute local volume errors gives error at most $e_L/6$ on volume. A bound $e_G$ on the Laplacian and quadrature errors gives $e_G/(2R)$ on area. Differences need errors from both settings. Small-ball variations require errors below the curvature order.

At fixed proper radius the [small-ball expansion](../../../entropy/response/README.md#2b--fixed-volume-and-fixed-radius) and [Lean identities](../../../entropy/response/Response.lean) give $R\,\delta A|_R=5\delta V|_R$ to leading order. Restoring the volume subtracts $2\delta V|_R/R$ from the area variation. For a common calibration this requires
$$
 3\delta G=5\delta L,\qquad
 \delta A|_V=\frac{3b}{4R}\,\delta(G-L).
$$
Thus the drift comparison is a separate test for an entropy variation $s$ requiring $\eta\,\delta A|_V=-s$. Setting $b$ from this equation would not test it. For nonzero variation the flat identity $\delta G=\delta L$ cannot supply both requirements. A variable step calibration or moving boundary requires its own measured derivative.

## Four local cuts on 202

Use the [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json), SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a, job 20261216-v5-r13952-02, shot zero, [matched opening](../../consensus/README.md), and [98 paired fields](../../loggate/README.md). Add 1597150000 to short keys. At 790→796 only field 11 changes, from zero to −3. Only word 340 was archived in this cell. The other fields are fresh alternatives. The registered 15-home tree parks links 0 and 6. Use tag 1 among 5 at observer 0 (1118) and the same sector's transported links for every launch, as in the [aperture experiment](../../area/README.md). The changed charge and an equal-charge colour tag are controls.

Read the tag after **each active layer**. Participating homes mark their own contacts. Inactive homes retain their answer. Match the local reports in sealed priority order. A single tag has one link word per location. Uniform exposure, one per home at every opening, is stationary since each measured gate is doubly stochastic. There is no closed interior class since every direct move and wait has positive probability and the tree is connected. Each edge appears once per list and its two directed flows equal its switch probability. This counts movements, including within-list reversals across the region. There is no assumption of elapsed proper time per layer.

Use as $r_i$ the actual [first delivery counts](../../../../../openwave/world/origins.json) of the participating homes at the specified receiver, retaining all priority paths of the primary network for the ruler. The [contact theorem](../../../../../openwave/world/RULER.md) gives unit step lengths on enrolled edges, so the squared-step cost counts moves. The cut is restricted to surveyed homes. It need not be an entire region of a wider space. At 790 alone take the singleton, where only the known adjacent unit distances are needed.

| Receiver | Radii of 790,796 | Radius of cut | $R\,\delta A_*/\delta V_*$ | Smooth target |
|---|---|---|---:|---:|
| 790 | 0,1 | .5 | 3 | 5 |
| 1113 | 1,2 | 1.5 | 9 | 5 |
| 1118 | 2,3 | 2.5 | 15 | 5 |
| 1119 | 3,4 | 3.5 | 21 | 5 |

**Exact prediction.** Let $p$ be the transfer rate of the affected link and $d=r_{790}$. The two local sums give $\delta L=\delta p$ and $\delta G=(2d+1)\delta p$. This holds even if the cut radius is moved within the same gap. In all 98 pairs $\delta p=-.004983482277$ for contrast −4, $+.000715165697$ for +4 and exactly zero for 0. The signs follow from the increasing, decreasing and unchanged absolute detuning in the [two-site formula](../../echo/solve.py). Even allowing an extra positive relative gain on area, the best maximum relative mismatch at the last three receivers is 40 percent. Indeed the two extreme predictions 9 and 21 balance about 5 only at gain $1/3$.

The replay checks all 98 differences at 160-bit precision, with rounding below $10^{-12}$ on the displayed shifts. For 346 and 340 it separately constructs the v5 material and electric gates and solves the first-exit equations, with agreement better than $10^{-11}$. At 1118 the two observed sums $L,G$ move from 10.465736290, 17.445277703 to 10.460752808, 17.420360291. The count of nine surveyed homes stays fixed. Kac residence in units of appointments and this squared-step volume give different variations.

**Minimal extra range test.** With fixed alternative proper ranges and the same single changing crossing of length $\ell$, consistency would require $3(r_{796}^2-r_{790}^2)=5\ell^2$ at each centre. No fit of overall intensity enters. These finite results exclude the stated common calibration on the contact ruler. Curved proper distances, other propagation laws and additional source-dependent local responses remain open. They do not exclude an Einstein limit.

From the RER root

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.exitarea
.venv/bin/python -B -m "$p.current"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/exitarea
~~~
