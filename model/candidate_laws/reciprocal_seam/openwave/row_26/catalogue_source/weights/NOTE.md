# Can one distant pair weigh what the three openings emit?

**At 52–56 two sets of local electric readings recover the outgoing field work of all eight launch words.** The mean is $1831/125280=0.01461526$ action units per paired comparison. It includes the silent word and every source flag. No pull, frequency fit or model of the emitter enters the receiver's inversion. Two groups with the same mean work and the same mean electric trace differ in their local fluctuations.

[Observer catalogue](https://ldc.floatingpragma.ai/catalogue.html#memory) · [Three openings](../../../row_04/selection_free/README.md) · [Receiver](../../../row_04/local_copies/README.md) · [Code](weigh.py) · [Readings](readings.json) · [Independent checks](test_weigh.py)

## Same launch, two measurements

Use the complete Level 1 component of observer 0, release `20261203-electric-seams-v1`, seed 2026120113. The run manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [catalogue file](https://github.com/muellerberndt/large-defect-collider/blob/deb493ac9f6f5254f396dbd8542d3504dab01194/docs/LSS/data/observer-readings/free-tests.json) supplies `localCopies` and `selection` from the original 44 receipts. Both are unchanged in the [48-receipt catalogue](https://github.com/muellerberndt/large-defect-collider/blob/51d3d097c080de16b3246cd4461e9ab22d77a078/docs/LSS/data/observer-readings/free-tests.json) and [52-receipt catalogue](https://github.com/muellerberndt/large-defect-collider/blob/cefdd578f479176c1f406c36aca424b1f53897b3/docs/LSS/data/observer-readings/free-tests.json). The replay checks both against their digests, contact orientations and run. The archive supplies the enrolment. All launches and subsequent readings are simulated on fresh copies. The Level 202 quiet witnesses and the [confined face contrast](../README.md) describe different preparations.

On 1–3, 10–11 and 25–66 put doubles opposite vacancies with the nine balancing colours in `guards` and neutral uppers elsewhere. Start on the stationary gradient with the c5 transverse ground. Keep the [corrected flags and reset](../../../row_04/capture/PROOF.md#all-locally-corrected-flags). For each contact the signed electric write in the listed orientation is 0 or 3 thirds, with equal probability. Allow one c2 comparison between the write and its inverse. The three local reports give the word in the order above. Each has probability $1/8$. There is no later current. The named observers match continuing records under c3 and c6. Zero is the reset at the start of free propagation.

Each receiver bank uses the [52 calibrated slots](../../../row_04/local_flight/README.md), ranging from 0 to 1019. At 52–56 read one signed electric mean per slot on independent copies, subtracting the steady reading and sorting by the source reports. Call the column of means $y$. Repeat one comparison later to obtain $g$. Compare ages 0 and 1, then 150 and 151. All four ages are measured from the same kind of reset. The receiver separately measures the effect of its own unit kick $\exp(-i E_{52,56})$ on later means on blank copies. This is the calibrated local phase actuator of the [two-meter test](../../../row_04/local_copies/README.md#two-independent-meters).

| Word | Work at the opening | Inferred at 52–56 in both comparisons |
|---|---:|---:|
| 000 | 0 | 0 |
| 001 | 29/2160 | 0.013425926 |
| 010 | 35/3132 | 0.011174968 |
| 011 | 1541/62640 | 0.024600894 |
| 100 | 41/6264 | 0.006545338 |
| 101 | 139/6960 | 0.019971264 |
| 110 | 1/72 | 0.013888889 |
| 111 | 59/2160 | 0.027314815 |

For this fixed menu of eight repeatable preparations, even the mean at count 28 separates the words, with smallest gap 0.01462974. It cannot identify a word on one noisy trial or exclude a different emitter with the same signal. The work reconstruction uses the full banks.

## Why the local comparison gives work

Let $R_{ij}$ be the effect of the kick at slot $j$ on the reading at $i$ for $i>j$. Complete by antisymmetry, with zero diagonal. This uses only positive waits and assumes the stationary response. Solve $Ra=y$. The receiver's answer is
$$
 W=-\tfrac12 a^\top g.
$$

To prove the formula use the moving sector of the [registered c2 and c4 equations](../../../../SPEC.md#declared-construction). Write the radiative displacement $x=(E,\Phi)$ with face flux $\Phi=AB$, face area $A$, oriented boundary $C$, and $\kappa=18$. Each field step $T$ gives $\Phi'=\Phi-h C^\top E,\ E'=E+h C A^{-1}\Phi'$ with $h=1/3$. The bracket matrix is $J=\kappa\left(\begin{smallmatrix}0&C\\-C^\top&0\end{smallmatrix}\right)$. Its restriction to the moving sector is invertible. The 27 faces give 26 independent circulations and 26 conjugate fluxes. A common gradient and total flux have been removed.

In the coordinates at the start of a bank let $v_i^\top$ be the row predicting slot $i$ and $V$ the matrix of rows. Pulling the calibrated kick back through the symplectic step gives the increment $Jv_i$. Thus $R=VJV^\top$, $y=Vx$, $g=VTx$. The measured invertible $52$ by $52$ matrix $R$ certifies that $V$ is invertible on this sector. Hence $x=JV^\top a$ and
$$
 -a^\top g/2=x^\top J^{-1}Tx/2
 =\frac{h}{2\kappa}
 \left[E^\top E+\Phi^\top A^{-1}\Phi-h E^\top C A^{-1}\Phi\right].
$$
The last identity follows by substituting both updates, using $C$ between its range and the zero-sum flux subspace. This is the conserved quadratic work. For a displaced c5 ground the covariance is the blank covariance. Consequently this also equals the excess expected work in each conditional preparation. A change of covariance could add work invisible to these means. The [independent covariance test](../../../row_04/local_copies/README.md#why-those-moments-suffice) addresses that possibility.

At launch let $b$ be the three seam deposits padded with zeros elsewhere and $K=C A^{-1} C^\top$. The release after reset has $\Phi=-hC^\top b$ and $E=-h^2 Kb$. The two terms in $b^\top K^2b$ cancel. The independent prediction is therefore $h^3 b^\top Kb/(2\kappa)$. The shared face of 1–3 and 10–11 lowers the joint price by $1/261$. Adding the three isolated prices would miss that contribution.

## Weighing every trial without reading a source flag

The same pair can ignore the source reports entirely. At ages 0 and 1 let $P_{ij}$ be the excess symmetric product of $g_i$ and $y_j$ over matched blank copies. Use a fresh trial for each pair, measuring the earlier slot first. The [two-meter identity](../../../row_04/local_copies/README.md#two-independent-meters) gives this symmetric product directly. At coincident slots use the first meter's second moment. Subtract the common steady offset before forming products. Each reported value is an ensemble expectation.

Symmetrize the quadratic identity for $W$ and subtract the blank. It gives the complete excess mean work on the moving sector for any preparation with finite second moments,
$$
 \langle W\rangle_{\rm excess}=-\tfrac12\sum_{ij}(R^{-1})_{ij} P_{ij}.
$$
For the actual launch all eight conditional covariances are those of the blank. The forward calculation therefore forms $P$ by averaging the eight outer products $g y^\top$. The receiver takes only $P$ and $R$ as inputs. The [receipt](readings.json) gives **0.014615262 within 0.00001**. This interval covers the individual launch prediction averaged over all words. An extra quantum in one frequency direction preserves every displacement mean. The tests replace the incident vacuum by one quantum in turn on lines 1, 14 and 26. The symmetric products identify the added work $h\nu$ on each line at the [separate frequency calibration](../../../row_04/quantum_flight/PROOF.md#the-measured-preparation).

For errors at most $\epsilon$ in each product after blank subtraction, the error bound on this inference is
$$
 \frac{52}{2}\frac{\|B\|_\infty}{1-\rho}
 \left(\rho\max_{ij}|\hat P_{ij}|+\epsilon\right)
$$
with $B,\rho$ as below. This uses $\|R^{-1}-B\|_\infty\le\rho\|R^{-1}\|_\infty$. The calculated bound is $3.19\,10^{-6}$ rounded up before final display rounding.

## Precision and controls

The replay computes the responses with integer arithmetic. For receiver seam unit vector $e$, put $u_0=0$, $u_1=-Ke/9$ and $u_{n+1}=(2I-K/9)u_n-u_{n-1}$. Symmetry gives the signed reading at age $n$ as $b^\top u_{n+1}$. The blank kick response at lag $n$ is $54 e^\top u_n$ since the kick shifts $\Phi$ by $-\kappa C^\top e$. The implementation scales $u_n$ by $D^n$ for $D$ three times the least common multiple of the corner counts. Only the output is rounded.

Assume total absolute errors $\epsilon\le10^{-12}$ per reported kick and mean, including calibration. No finite sample precision is claimed. For rounded data $\hat R,\hat y,\hat g$, approximate inverse $B$ and solution $\hat a$, the replay checks
$$
 \rho=\|I-B\hat R\|_\infty+52\epsilon\|B\|_\infty<0.001,\qquad
 \|R^{-1}\|_\infty\le\|B\|_\infty/(1-\rho)<346 .
$$
It bounds the maximum coefficient error by $\delta=346(\|\hat y-\hat R\hat a\|_\infty+\epsilon(1+\|\hat a\|_1))$. The work error is at most $[52\delta(\|\hat g\|_\infty+\epsilon)+\epsilon\|\hat a\|_1]/2$. The rational checks use the unrounded inverse bound. Each displayed answer has error below $2\,10^{-8}$ including display rounding.

Freezing the intervening step gives zero on all words. Reversing the banks reverses the sign. With the same detector and a single intervening step of size $1/4$ all seven active readings fall below the predicted intervals. Their deficits range from 0.00091049 to 0.00360243. The smallest misses an exploratory floor of 0.001. A bridge receiver has zero calibration response and cannot make the inference.

Compare the four words with first and third bits equal against the complementary four. Both groups retain the same mean work because the corresponding contacts share no face and the first two bits have the same joint law. Every single-contact mean also agrees. At 52–56 the difference in second electric moments is the product of the two isolated responses, by expanding the square. It is −0.00108334 at count 28 and +0.00866328 at count 58. Both groups enter the overall work with equal weight. A scalar work value alone cannot predict the local fluctuations of this radiation.

The result weighs the emitted radiation on a fixed chart. It supplies neither a rest energy for the triggering stocks nor a rule converting this work into a common attraction. A gravity implication would need this same measured source, including any work remaining at the emitters, and an independently calibrated response of released probes.

From the research repository root, omit `--archive` without the mounted run and `--collider` without the adjacent Collider checkout.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.weights
.venv/bin/python -B -W error -m "$m.weigh" --archive --collider
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_weigh"
~~~
