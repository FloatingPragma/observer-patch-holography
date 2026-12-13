# Can another detector fix the shape of the angular cover?

**Yes for the colour comparison, given a shared response to each pulse.** The three signed spin readings alone permit arbitrary common linear distortion. Five other readings determine a shape even if the two groups of detectors have different unknown linear calibrations. The result concerns directions on the comparison instrument. It gives no absolute length and does not yet identify a spatial strain of the powered source.

[Angular cover](../../../../../../../../../row_28/record_ball/recovery/ports/cover/README.md) · [Measurement law](../../../../../../../../../../coupled/ELECTRIC_READERS.md) · [Replay](read.py) · [All 60 predictions and tests](readings.json) · [Independent checks](test_shape.py) · [Lean uniqueness steps](Shape.lean) · [Required strain reading](../NOTE.md)

## Two comparisons on disjoint settings

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The [archive reader](../../../../../../../../../row_28/record_ball/recovery/ports/cover/read.py) verifies the counts and their association to the rows. Reporting owners compare the plus frequency on a corrected signed pulse with that on the inverse at the same port and blade. Pool by setting across the reporting core. This is an analyst's comparison, with no assumption that observer 0 received the entire pool.

1. Use **300,795** trials on charts 30 and 31 for the three imaginary colour blades 13, 7 and 5. Reverse the second sign. Call the three differences $x_i$ at port $i$.
2. Use **383,636** other trials on chart 30 for blades 0, 1, 4, 6 and 12. Call their five differences $q_i$. These are two diagonal differences and three real off-diagonal readings.
3. Predict the sixty real differences on chart 31. Only then score the **119,311** trials in those settings. No prediction uses an outcome of these trials. Each trial has one blade.

The split is retrospective. The archive and the registered responses were known, and the alternative predictions were inspected in this analysis. The holdout provides separate records under the conditional shot model. It is neither a new simulation nor a prospective test.

## How two unknown calibrations leave one angular metric

Take a unit direction $v=(a,b,c)$. The [registered colour pulse](../../../../../../../../../../coupled/joint_structure.py) uses $(I-vv^T-i[v]_\times)/2$. In the corrected comparison the imaginary and real contrasts are
$$
 x=g v,\qquad q=g\big((b^2-a^2)/2,(c^2-b^2)/2,-ab,-ac,-bc\big),
 \qquad g=(3+\sqrt3)/25 .
$$
This follows by taking the trace against each listed blade in the [signed return](../../../../../../../../../row_28/normal_transport/README.md). The five components are an invertible linear reading of the traceless part of $vv^T$. No ideal port angles or port permutations are needed to estimate the shape.

Allow the larger class
$$
 x_i=h_i A v_i,\qquad q_i=h_i B(v_i v_i^T-I/3),
$$
with independent unknown common invertible maps $A$ and $B$ on the three- and five-dimensional spaces and arbitrary positive gains $h_i$ **shared across the two measurements of each port**. These equations are hypotheses about the means. The two charts must agree on their corrected means to pool them. A separate free gain for each measurement at every port would invalidate the inference.

Find positive weights $w_i$ such that $\sum_i w_i q_i=0$. The replay projects the vector of ones onto the left nullspace of the measured twelve-by-five table. It checks the annihilation and $0.5<w_i<1.3$ in rational arithmetic. This projection depends only on the column space. On the hypothesized means such a balance implies
$$
 \sum_i w_i h_i v_i v_i^T=sI,\qquad s=\tfrac13\sum_i w_i h_i.
$$
For $M=s^{-2}A^{-T}A^{-1}$ it follows that
$$
 M^{-1}=\sum_i\frac{w_i x_i x_i^T}{\sqrt{x_i^T M x_i}}.
$$
The cosine between settings $i,j$ is therefore
$$
 \cos \theta_{ij}=\frac{x_i^T M x_j}{\sqrt{(x_i^T M x_i)(x_j^T M x_j)}}.
$$
Reporting $M$ at determinant one removes its irrelevant overall factor. A common linear coordinate change in either detector does not change the estimated angles. Even a common rescaling of all the weights drops out.

**Why the solution is unique.** Use coordinates in which one positive solution is the identity. If another has largest eigenvalue $r^2$, each ratio of the new to old vector lengths is at most $r$. On its unit top eigenvector the old summands are nonnegative numbers adding to one. The new summands add to $1/r^2$ and each is at least the old one divided by $r$. Thus $r\le1$. On a bottom eigenvector the reverse inequality gives $r\ge1$. [Lean](Shape.lean) checks the two finite sum arguments. This proves uniqueness even with unequal gains.

For spanning nonzero readings and positive weights a solution exists. Let $F$ invert the right-hand side. It preserves positive matrix order and $F(kM)=\sqrt k F(M)$ for $k>0$. If the first two iterates bracket each other within factors $e^{\pm a}$, each next pair does so within $e^{\pm a/2}$, then $e^{\pm a/4}$ and so on. The geometric sum bounds the iterates above and away from zero and makes them Cauchy. Continuity gives the fixed point. The replay applies 60 iterations and checks the whitened matrix residual numerically. The [tests](test_shape.py) recover four unrelated orthonormal triples with unequal gains and two different linear distortions. Changing the gain of one spin reading alone breaks the recovery.

**Why the shared gain matters.** The [counterexample](test_shape.py) uses the six lines $(1,\pm1,0)$, $(1,0,\pm1)$ and $(0,1,\pm1)$ with both orientations. Stretch the first coordinate by $6/5$ and normalize. Two previously orthogonal directions now have cosine $11/61$. An inverse linear detector map and the lengths before normalization recover the first readings. For the second readings use gains one on the first four lines and $94/61$ on the last two. The six new weighted traceless tensors sum to zero and span five dimensions, just as the original six did. Thus an invertible common map takes them to the original six. Separating the gains can leave **all eight readings** unchanged while the angles change.

On the sample, the twenty inferred face shares range from **0.384 to 0.853 steradians**. These are noisy estimates. Their variation cannot be read as physical shear. The algebraic positivity test applies to the sample. No confidence interval on the underlying metric is claimed.

## What the separate readings say

To predict actual detector counts, use the declared real blade calibration and gain $g$. There is still an orthogonal convention to settle. On chart 30 recover the principal axis of each traceless tensor from its five components. Fit the common orthogonal map between the inferred directions and those twelve axes by least squares, enumerating their relative signs. Apply the formula for $q$ above to the resulting directions. The fit never uses the chart 31 real readings.

A twofold stretch of the first coordinate preserves the previous one-sheet test while changing angles. Apply it to the raw spin readings or the inferred directions in their Cholesky frame, normalizing each vector again. Give each alternative the same independent chart 30 alignment. Also compare the undistorted detector axes with and without re-alignment.

| Chart 31 forecast | RMS error in plus differences | Held position against this alternative | Simultaneous half-width |
|---|---:|---:|---:|
| Inferred shape | 0.02352 | Reference forecast | |
| Stretched detector axes | 0.02543 | 0.594 | 0.476 |
| Stretched inferred directions | 0.02676 | 0.666 | 0.488 |
| Direct axes with orthogonal alignment | 0.02234 | −0.048 | 1.470 |
| Direct axes as declared | 0.02277 | 0.251 | 1.188 |

For each comparison let $f$ be the inferred forecast, $b$ the alternative and $y$ the held readings. Use a weighted inner product with weight $1/(1/m_++1/m_-)$ for each difference of frequencies. Remove any multiple of $b$ from $f$ by orthogonal projection, leaving $d$. The reported position $\langle d,y\rangle/\langle d,d\rangle$ has expectation **zero** under any common gain multiplying $b$, and **one** under $f$. Conditional on the training data and booking counts, independent Bernoulli shots give a two-sided Hoeffding tail $2\exp(-2t^2\langle d,d\rangle)$ at distance $t$ from its expectation. The displayed half-widths round up $\sqrt{\log(800)/(2\langle d,d\rangle)}$ for 99% simultaneous coverage on these four fixed comparisons. This calculation does not account for exploratory choice of tests.

The two stretches are separated from zero on this comparison. The ordinary registered detector already does slightly better in RMS error. The holdout resolves neither a correction to its axes nor the detailed angular errors of the reconstruction.

## What an experiment on the source would still need

All comparisons concern signed colour returns. There is no clocked rotation or measured dilation of the twelve contacts around the powered pair in these counts. The same angular records are compatible with rescaling every physical length. The [physical attachment theorem](../../../../../../../../../../../../../Lean/Screen/SeamCurrentPhysicalMetricAttachment.lean) still requires the vertex, seam and cell measurements to refer to the same physical metric. A before-and-after angular calibration on the actual source could control shape changes. The trace-pressure test also needs an independent nonzero change of proper scale at fixed clock calibration.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.shape
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | diff - "$d/readings.json"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Shape.lean")
~~~
