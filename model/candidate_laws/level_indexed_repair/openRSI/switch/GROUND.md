# Which four points belong in the same three-dimensional chart?

**2a and 2b · OW-26 · Same 24 tours as the [reciprocal comparison](RECIPROCITY.md).** The six work distances among U, B, W and D fit one Euclidean tetrahedron exactly. If every exit is also drawn at one common point O, the full set of readings cannot fit in Euclidean three-space. The conflict concerns the interpretation of an auxiliary ground. It provides no measurement of a fourth spatial direction.

## A prediction from overlapping charts

At each registered entrance on A’s receipt clock follow each reader's last issues to the terminal exit. In order U, B, W, D, use the three [selected exits][four] and half the count for D's two exits. The measured frequency matrix and its inverse are
$$
 M=\frac1{55}
 \begin{pmatrix}
 21&8&3&1\\8&24&9&3\\3&9&24&8\\1&3&8&21
 \end{pmatrix},\qquad
 L=\begin{pmatrix}
 3&-1&0&0\\-1&3&-1&0\\0&-1&3&-1\\0&0&-1&3
 \end{pmatrix}.
$$
The [work ruler][ruler] takes entries of $M$ as inner products of displacements from O. Thus squared differences are $M_{ii}+M_{jj}-2M_{ij}$. These are derived from path counts. A proper range calibration would require another comparison.

Withhold the U,D entry and its reverse. Fit O,U,B,W and O,B,W,D separately. The B,W plane through O is common. Eliminate those two coordinates by a Schur complement. For endpoint entry $m$, the residual inner products are
$$
 \begin{pmatrix}1/3&m-1/55\\m-1/55&1/3\end{pmatrix}.
$$
In three dimensions only one normal is available. Either orientation of the second chart therefore predicts $m=1/55\pm1/3$. The readers find **$1/55$** in each direction, including each numbered D exit separately. This is a consistency test on the census, with no sampling uncertainty or independent prospective trial.

Allow every entry to change by at most $\epsilon$ instead. For a singular fit and any nonzero null vector $x$ of that fit, take $s$ to be its coordinate signs. Then
$$
 x^\top Mx\le\epsilon\|x\|_1^2,\qquad
 \|x\|_1^2\le(s^\top Ls)x^\top Mx\le18x^\top Mx.
$$
Thus at least one entry must change by **$1/18$ or more**. This is sharp for real Gram entries. For alternating signs, $M-ss^\top/18$ is positive semidefinite of rank three. Its U,W entry is negative, so this example is unavailable as a table of terminal frequencies. The lower bound still applies to such tables.

## What the readers can reconstruct without a location for O

$M$ is positive definite. Take four vectors realizing it and project O onto their affine hull. The projected origin has barycentric weights $L\mathbf 1/(\mathbf 1^\top L\mathbf 1)=(2,1,1,2)^\top/6$. Its squared height from O is $1/6$, since its inner product with each vector is $1/6$. Subtracting $\mathbf 1\mathbf 1^\top/6$ from $M$ leaves all six differences invariant and gives a rank-three Gram matrix.

Use the square of six times the Euclidean tetrahedral volume for comparison. For U,B,W,D the answer is **$6/55$**, also the frequency that all three internal bonds are present. For O,U,B,W it is $3/55$. Replacing O by its projection changes the latter to $2/165$, since the projected point has weight $1/3$ at D. Preserving all distances among the readers need not preserve a volume defined using O.

## Which volume is fixed during the entropy test?

Use the [same exterior variations and notation](RECIPROCITY.md#which-frequencies-force-the-derivative). Suppose $K F_i=R_i$ for all three paths. Divide the column for D by $K$, including its diagonal, and let $t=(c-2)/(2K)$ and $g=2Kt/(1-t)$. Work near $K=1,a=3,c=8/3$. The full inverse is then
$$
 L=\begin{pmatrix}
 a&-1&0&0\\-1&3&-1&0\\0&-1&2+g&-g\\0&0&-g&2K+g
 \end{pmatrix}.
$$
Indeed summing the visible completions gives the leading block of $M$ equal to
$$
 \Delta\begin{pmatrix}3c-1&c&1\\c&ac&a\\1&a&3a-1\end{pmatrix}.
$$
The D column above the diagonal is $t$ times the W column of that block. The D diagonal is $(1-p)/(2K)$, so its Schur complement is $(1-t)/(2K)$. Inverting gives the displayed matrix.

Write $B$ for the measured frequency of the three bonds UB, BW and WD occurring together. Let $V$ be the U,B,W,D tetrahedral volume in work units and $S=(6V)^2$. Then
$$
 \det M=\frac{\Delta(1-t)}{2K}=\frac QK,\qquad
 S=(\mathbf 1^\top L\mathbf 1)\det M=(a+1+2K)\frac QK,\qquad B=gS .
$$
For the middle equality change basis to three differences from D and the D vector. The squared height of the origin above the affine hull is $1/(\mathbf 1^\top L\mathbf 1)$. For the last equality count the possible exits of the connected path. A terminal at U, B or W has D paying W and contributes respectively $(a-1)t\Delta,t\Delta,t\Delta$. A terminal at D has W paying D and contributes $(c-2)\Delta$. These add to $gS$.

Holding the original $\Delta=3/55$ fixed gives at the reference
$$
 S'/S=79/96-K'/6,\qquad g'=-63/32-K'/2 .
$$
The resulting tests are different.

| Additional premise kept to first order | Required $K'$ | Independent consequence |
|---|---:|---|
| Fixed pooled D calibration | $0$ | $55p'=-193/16$ |
| Fixed U,B,W,D work volume | $79/16$ | $55p'=-305/4$ and $B'/B=-71/16$ |
| Same conversion from raw bond frequency to squared volume | $-63/16$ | $S'/S=71/48$ |

Thus no reciprocal continuation in this family can keep both volumes fixed **and** retain the reference conversion from the three-bond frequency. The conditional entropy gain would instead require $K'$ near $-1.0054$. None of these derivatives was measured by moving the aperture. The next discriminating preparation must vary $a$ on that same aperture, register the path frequencies in both directions, and check $Q,\Delta$ and $B$ on the same entrances. The choice of a physical volume and its coupling to gravity remain open.

Run `python3 -IBS reciprocity.py` here. It checks the two attachments separately, the observed matrix, the alternative normal orientations, the projection, and the volume and bond identities at the reference and on supplied comparison curves.

[four]: ../../experiments/tidal_shape/reply_area/four/README.md
[ruler]: ../../experiments/tidal_shape/reply_area/README.md
