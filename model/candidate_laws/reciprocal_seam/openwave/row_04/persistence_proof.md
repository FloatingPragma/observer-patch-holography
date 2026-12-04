# A delayed exterior read of the released charge

On the Level 202 radius-24 camera, 29 of 37 ordinary pair births give an exterior station a persistent way to distinguish which endpoint carried the negative charge. The station reads one oriented seam sharing neither birth endpoint. For every starting tick, its mean over ten consecutive free field readings orders the two sharp alternatives in the direction predicted from their release. Every longer window gives the same ordering. The other eight births leave the unit difference on the forming seam at every tick and give zero contrast at every disjoint seam. [Camera and birth cohort](RELEASED_PHASE.md) · [Exact readings at every birth](persistence_proof.json)

The comparison uses matched sharp preparations. At each strict double–vacancy contact the native write produces two weak assignments. Select by the left endpoint's weak sign on each preparation and compare the copies with neutral left against those with charged left. Both share the same incoming electric and magnetic words. After division by three thirds per charge unit, the outgoing electric difference is a unit current $j$ along the forming seam. The magnetic difference starts at zero. Common ambient fields cancel under free evolution. The receiver measures this difference by comparing records across preparations. The camera archive supplies the contacts and the enclosed geometry. The delayed receiver readings come from the executable field update. [Calibrated charge and repair](../../electric.py) · [Selection and replay](persistence_proof.py)

Select every simple enrolled hexagon. For a forming seam incident on a hexagon, take the first such face in canonical address order, then its first unoriented seam in address order sharing neither endpoint of the source. Read from the smaller address to the larger. This rule uses the camera before inspecting a flux. For a birth incident on no face, read its forming seam and retain the absence of an exterior signal. For example, the birth at 1557803337–1557806214 gives receiver 1557803336–1557803339 a mean of $-2029/13122$ in its first eight reads, including the release tick. Its limiting contrast is $-1/6$ in electric charge units. Every window of at least four readings at this receiver has negative contrast.

## What the two endpoint stations can resolve at every tick

The two stations read all their incident electric seams on the same sharp copy and count their shared seam once. Let $e$ be the vector of between-branch differences on these seams and $D_I$ their two outward-sum rows. The strict current gives $D_Ie=(1,-1)^T=q$. Every free face step preserves both sums since $DC=0$. The smallest squared difference allowed by these two readings has an exact local solution. For endpoint degrees $d_a,d_b$, $D_ID_I^T$ has diagonal entries $d_a,d_b$ and off-diagonal entries $-1$. Solve $D_ID_I^Tp=q$. Then $e_{\min}=D_I^Tp$ has the required cuts, and every other solution differs from it by a vector orthogonal to it. Its squared norm is

$$
f=q^Tp=\frac{d_a+d_b-2}{d_a d_b-1}.
$$

For an isolated pair the two rows describe the same single seam in opposite orientations, giving $f=1$. The 37 births give $f=1/2$ at 20 sources, $3/5$ at 13, $2/3$ at three and $1$ at one. Thus at every tick the two vectors of incident readings differ by Euclidean distance at least $1/\sqrt{2}$ across the cohort, including the eight births with zero exterior contrast. Measurement errors of norm strictly below $\sqrt f/2$ on each arm leave their vectors separated. These are deterministic margins in units of the calibrated seam read.

Summing the variances of the individual seam readings over the two native branches gives $p(1-p)\|e\|^2$ for branch weight $p$. The repair amplitudes give $p=1/2$ in either orientation, so the sum stays at least $f/4$, with a uniform lower bound of $1/8$ in squared charge units. This variance uses both outcomes of the birth. Minimizing over the two endpoint constraints gives a local floor. The rest of the camera fixes additional divergences and the initial field fixes its circulating component. On a four-site path the two central stations have local minimum $2/3$, whereas fixing both exterior cut differences to zero forces squared norm one. [Exact lower bounds and native checks](test_persistence_proof.py)

## What survives free evolution

Write $C$ for the oriented seam-by-face incidence matrix, $D$ for the site-by-seam divergence and $h=1/3$. With all ordinary matter services quiet and every enrolled face open, the sharp difference evolves by

$$
B_{n+1}=B_n-hC^TE_n,\qquad E_{n+1}=E_n+hCB_{n+1}.
$$

The 188 face columns are independent. Exact integer matrix multiplication verifies the rational inverse of $K=C^TC$. Its inverse has maximum absolute row sum at most two and $K$ has maximum absolute row sum twelve. Thus $1/2\leq\lambda(K)\leq12$. These bounds belong to this finite aperture.

The stationary electric projection of a release is $E_*=(I-CK^{-1}C^T)j$. Since $C^TE_*=0$ and every change to $E$ belongs to the range of $C$, this component survives every step. Write $u=E-E_*$. Direct substitution in the update preserves

$$
Q=\|u\|^2+\|B\|^2-h\langle u,CB\rangle
 =\|u-hCB/2\|^2+\|B\|^2-h^2\|CB\|^2/4.
$$

The upper spectral bound gives $\|B_n\|^2\leq3Q/2$ at every tick. If a reader has oriented seam vector $r$ and $w=K^{-1}C^Tr$, summing the magnetic update from any tick $s$ gives the exact difference between its mean and its stationary reading,

$$
\frac{1}{T}\sum_{n=s}^{s+T-1}r^TE_n-r^TE_*
=-\frac{w^T(B_{s+T}-B_s)}{hT}.
$$

At release, $B_0=0$ and $Q=j^TCK^{-1}C^Tj$. Put $A^2=(27/2)Q\|w\|^2$. The absolute error is at most $A/T$ for a window beginning at release and $2A/T$ for a window beginning at any tick. Every window with $T>2A/|r^TE_*|$ therefore has the sign of the limit whenever that limit is nonzero. The receipt gives exact rational limits, error constants and integer sufficient windows for each receiver. All 29 disjoint receivers distinguish the alternatives for every window of length five or more beginning at release. The common bound for arbitrary start times is ten. A perturbation to the initial electric word in the range of $C$, or any finite initial magnetic perturbation, preserves the limit. Its energy sets its own error bound. [Native individual readings and perturbed release](test_persistence_proof.py)

## Which part is fixed by the charge?

The complete camera has 901 stations, 1,148 enrolled seams and seven connected components. Divergence has rank 894. Among the 960 stationary electric directions, 894 are gradients and 66 are divergence-free as well as curl-free. The local charges fix the gradient part. The initial circulation can change the other part. As a control, place unit current on each oriented seam of the closed 20-seam walk in the receipt. Every station has zero charge difference. The seam between 1557803328 and 1557803840 belongs to no enrolled face, so it reports $-1$ against the blank comparison at every tick. The equal-charge preparations have different persistent readings. A common ambient preparation is consequently part of the inference from an exterior signal to the weak outcome. [Control path and exact rank](persistence_proof.json)

The sign result concerns a pair of distinguishable sharp records. Coherence between the alternatives has a separate joint detector. The elapsed times count the native one-third face updates. Species identification and a physical lifetime require measurements connecting the charged weak sector to a species and this update count to a clock.

Run from the OPH root with the repository's Python dependencies.

~~~sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_04.persistence_proof --verify
python -B -O -W error -m unittest model.candidate_laws.reciprocal_seam.openwave.row_04.test_persistence_proof
~~~
