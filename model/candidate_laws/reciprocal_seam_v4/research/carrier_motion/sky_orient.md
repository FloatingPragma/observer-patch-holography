# Comparing the signed electric windows in a common frame

**2a · Observer measurements.** Four receivers can share their local transverse directions and signed electric changes through one calibrated colour analyzer. Giving that comparison a propagation direction in the Maxwell reconstruction takes an independent delay measurement. The prepared link can rotate the measured frame while the electric histories remain fixed.

[Signed electric windows](sky_signal.md) · [Recorded counts](sky_orient_tapes.json) · [Decoder](sky_orient.py) · [Report](sky_orient.json) · [Tests](test_sky_orient.py) · [Finite identities](SkyOrient.lean)

## Which records are compared?

Use release `20261203-electric-seams-v1`, Level 202, run `level202-r13952`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The two signal receivers are 1358954730 and 1358954733 in one window, 3740017061 and 3740017069 in the other. The gateway labels and original source placements come from the registered records. Each side port uses the packed peer recurrence and its certified native slot. The [electric comparisons](sky_signal_arms.json) are simulated follow-ups with the ten faces and fixed exterior of each window. They include the original write, reversal and blank. They give the outward changes $x_j$ in thirds at twelve written stops, with $\sum_jx_j=0$ and $|x_j|<1$.

The new experiment simulates a common detector. Give each receiver a colour link held fixed during its calibration and readout. It applies a hidden sequence of nine booked turns, each the pair of opposite pulses at angles $\pm\pi/6$ on a randomly selected circular port and its conjugate. These are legal colour operations on prepared stocks. Delivering those stocks to one common detector, retaining the link and coupling each tagged port to its electric reading are supplied. No shipment between the two archived windows was observed.

For the clock comparison, match local face stops 1 and 8 with their tagged detector write numbers $a,b$. Under the apparatus assumption of an affine relation, stop $d$ has detector write number $a+(d-1)(b-a)/7$. All four spare tags at stop 11 agree. The marks are local records with scheduled extra writes. They register the tests against a common launch protocol. The affine law, matching of launches, conversion to elapsed time and access to longer physical delays require their own evidence on any other apparatus.

## What the analyzer can read

First calibrate the analyzer by the [one-stock survey](compass_map.py) on all twelve open ports. The upper nonconstant band has rank three. Taking the law's four allowed inner products $1,-1,\pm g$, $g=1/\sqrt5$, the measured Gram entries fix one table within $.00012$. Three analyzer directions on slots 0, 1 and 5 have least Gram eigenvalue above $.55$. Their common axes are arbitrary up to one orthogonal change. Slot 8 is reserved.

A pulse on circular standard $p$ has signed contrast $r\cdot p$ against analyzer $r$. For example, write $P(p)=(I-pp^\mathsf{T}+i[p]_\times)/2$ in a common Cartesian basis with the chosen handedness. Taking the trace against $P(r)-\overline{P(r)}$ gives the stated contrast. A real rotation transports $P(p)$ into $P(Up)$. The two circular outcomes count with opposite signs and the remaining outcome gets a fair sign. A three-probe reading determines the transported vector. The fourth contrast is a prediction.

Send the three labelled circular pilots $p_j$ from each receiver. Their Gram matrix has off-diagonal entries $-g$. Put

$$
 c=\sqrt{(1-2g)/3},\quad \rho=\sqrt{1-c^2},\qquad
 n=\frac{\sum_jp_j}{3c},\qquad e_j=\frac{p_j-cn}{\rho}.
$$

The Gram matrix gives $|n|=1$ and $p_j\cdot n=c$. The $e_j$ form a unit planar triple with mutual inner products $-1/2$. The labelled unit edge differences of each regular electric window have this same Gram matrix. The correspondence is the unique linear isometry of these two planes carrying those labels. For example the positive axis of the first axial test at 1358954730 is the **negative** of the direction labelled by 1358954731. An orthonormal pair from any ordered triple is $e_1,(e_2-e_3)/\sqrt3$. A handedness convention is needed to identify its cross product with a chosen normal.

To send one reading, pick $j$ uniformly. Send its pilot or the opposite with probabilities $(1\pm x_j)/2$. The generator marginalizes this randomized experiment exactly before drawing counts. The analyzer measures the projections of

$$
 w=\frac13\sum_j x_jp_j,\qquad
 n\cdot w=0,\qquad 3p_j\cdot w=(1+g)x_j .
$$

Thus $(2/\rho)w$ has planar projections $x_j$. The same identities apply after each finite linear delay filter. The decoder reads neither the word of turns nor native receiver slots during inversion. It opens the electric histories for comparison after decoding. The [independent test](test_sky_orient.py) recovers $x$ directly by solving the three pilot equations, with no use of the stock Gram matrix. The stock calibration identifies the Euclidean frame.

## Resolution and controls

The sampling seed is 2026121538. Use $2^{48}$ independent draws per setting. For a signed mean, Hoeffding's inequality gives failure probability at most $2\exp(-2^{48}\epsilon^2/2)$ per entry at $\epsilon=6\,10^{-7}$. For each of 144 stock probabilities use $2\exp(-2\cdot 2^{48}(4\,10^{-7})^2)$. The union bound over these and 624 signed entries is below $3\,10^{-19}$ under the stated sampling law, with rounding below $10^{-12}$ per mean. This concerns simulated shot noise. Link drift, loss or clock error need separate tests.

After discrete Gram calibration, inversion amplifies the three signed mean errors to vector error at most $\sqrt{3/.55}\epsilon<1.41\,10^{-6}$. Both $w$ and each $p_j$ have norm at most one. Thus the dot-product recovery gives electric error below $7\,10^{-6}$ thirds and the spare contrast error is below $2.1\,10^{-6}$. The absolute filter weights sum to at most 36 by the second difference followed by averaging. The complete follow-up gives these maximum discrepancies.

| Comparison | Maximum absolute discrepancy |
| --- | ---: |
| Fourth probe over pilots and readings | $2.82\,10^{-7}$ or less |
| 432 recovered electric changes | $4.78\,10^{-7}$ thirds or less |
| Filtered electric changes | $3.13\,10^{-6}$ thirds or less |
| Exchange first two peer labels | above $.61$ thirds at each receiver |
| Shift by one matched stop | above $.23$ thirds at each receiver |

## 2b · Which geometry could these records identify?

Under direct identification of the native slots, the four triples give only two normals. They use $(0,2,8)$ or $(3,1,10)$. Pairs $(0,3)$ and $(2,1)$ are antipodal. Slots 8 and 10 have product $-g$. The remaining six cross entries are $+g$. The normal product is $(-2+5g)/(3-6g)=\sqrt5/3$. A test along the orthogonal missing direction has zero response to both normals, so this rule on these windows cannot approximate a full sky. After the four separately prepared turns the matrix of measured normals has least singular value $.12155$. The same electric histories admit both comparisons. The extra directions come from the links.

An independent propagation test can distinguish the choices. Use a reproducible pulse feature and four matched detector displacements from a reference, calibrated independently in the same material frame. Fix offsets by separate coincidences, with residual transfer delays measured or bounded. In the proposed phase $n\cdot X-T$, equal features at displacement $b_i$ require delay $\delta_i=b_i\cdot n$ in common units. For independent first three displacements with row matrix $B$, solve $v=B^{-1}\delta$ and compare directly with the pilot normal, including its sign and unit norm. Predict the fourth delay $b_4\cdot v$. With exact baselines and componentwise delay error $\eta$, the spare tolerance is $(1+\|b_4^\mathsf{T}B^{-1}\|_1)\eta$. A common rotation of the detector axes preserves this test. A turn applied only to the reporting link can change the pilot normal while the pulse delays stay fixed. The present experiment lacks those independent displacements and physical delay records. Sky coverage, angular weights and registration in the continuum limit remain open.

The [conditional forecasts](sky_orient.json) fix this comparison before any physical delay data enter. Take unit displacements along material directions 0, 1, 5 and 8 as measured in the analyzer frame. The row order is increasing receiver ID. Under the plane-wave hypothesis the spare reading must obey

$$
 \delta_8=\delta_1-\frac{\sqrt5-1}{2}(\delta_0+\delta_5).
$$

With exact displacements the spare residual tolerance is $(1+\sqrt5)\eta$. A single displacement along slot 1 separates the two candidate registrations by more than $.470$ in predicted delay at every receiver. Pilot error changes a predicted delay by at most $1.41\,10^{-6}/c<8\,10^{-6}$ for a unit baseline. Errors below $.23$ on each comparison suffice to distinguish the two proposals, allowing either or both to fail. This one comparison cannot recover a general bearing. The existence of such material displacements with calibrated light travel units is an assumption.

## Replay

From the research checkout run the following.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_orient_tapes.py --rer . --verify
.venv/bin/python -B -m "$m.sky_orient" | cmp - "$d/sky_orient.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_orient.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SkyOrient.lean")
~~~
