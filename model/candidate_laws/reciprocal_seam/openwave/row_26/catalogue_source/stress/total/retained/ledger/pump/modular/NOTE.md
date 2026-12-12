# One face difference measures the incoming work at every wait

**The twelve signed contacts recover the same blank score, $722/\sqrt5$ nats, at every free wait.** The uncertainty of a 16-bit reading has this initial slope within 0.042 nats. Enlarging the group to include more electric readers adds zero to the slope. That last result excludes this identification of the regional first law on two enclosing balls.

[Source](../read.py) · [Replay](read.py) · [Bounds](readings.json) · [Independent bin and aperture tests](test_modular.py) · [Lean identities](Modular.lean)

## One copy and one measured sum

Use the [catalogue pair](../../../../../../README.md) 77348 and 77458 in release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are calculated follow-ups on the archived contacts. Use the same stocks, gradient and c5 blank for source and control. On fresh copies hide the settings of the four strokes. Use the three incoming deliveries with probabilities $1/10,9/20,9/20$ and either overall sign equally. The control leaves no displacement. Compare only records after the final stroke at an agreed number of c3 advances. Include every exit.

The partners 1360241572 and 1360241575 and their rim neighbours can add the first face's signed voltages and subtract the second face's. Call this $X=d^\top E$ with $d=Cu$ and $u=e_0-e_1$. The stationary gradient drops out. With $Y=u^\top AB$ and $P=X-Y$, the [c4 quadratic and c5 blank](../../../../../../README.md#which-readings-are-available) give

$$
 H=(P^2+5Y^2)/432,\qquad
 \operatorname{Var}_0(aP+bY)=108(5a^2+b^2)/\sqrt5 .
$$

The work formula uses the classical displacements. The variance formula uses one quadrature on each copy. It needs no simultaneous measurement of $P$ and $Y$. In particular the electric sum alone has blank variance $648/\sqrt5$. The three displacements $(P,Y)$ before sign reversal are
$$
 (-228,-228),\quad(228,-228),\quad(-532,-76).
$$
Each costs 722. Their second-moment matrix is $216\cdot722\,\mathrm{diag}(1,1/5)$. The free step sends $(P,Y)$ to $(2P+5Y,2Y-P)/3$ and preserves this matrix.

For a reading in blank standard deviations, let $g$ be the standard normal density and $q$ the six shifted outcomes mixed with the stated probabilities. On fraction $p$ use the delivery, otherwise the control. The expected blank surprisal changes by exactly $pK$, where for every nonzero quadrature
$$
 K=-\int(q-g)\log g
 =\frac{\mathbb E(aP+bY)^2}{2\operatorname{Var}_0(aP+bY)}
 =\frac{722}{\sqrt5}.
$$
This is also the **right derivative at zero** of the entropy of $(1-p)g+pq$. The relative entropy correction is bounded by $p^2\int(q/g-1)^2g$, finite for these shifts. The conversion uses the conserved quadratic's energy spacing. A time generator priced per paired step instead counts a phase $\arccos(2/3)$ per quantum. Choosing the second delivery alone preserves the work but gives zero electric score at launch and a larger score than $K$ one count later.

## A two-sided comparison

The distinction between the frozen score and entropy matters here. At $p=1/1024$ the unbinned single-copy entropy slope is at most $\log 6-\log p<9$. Indeed the six-component entropy increase is at most $\log6$, and the remaining derivative is the difference of the two divergences against the mixture, bounded above by $-\log p$.

A different receiver can make the entropy slope quantitative on both sides of that reference. Pool **512 independent copies**, delivering on just one undisclosed copy with probability $p$ and otherwise none. Add the electric sums and divide by the blank standard deviation of their sum. The displacement falls by $\sqrt{512}$ and the mean work per copy has slope $722/512$. The 16-bit entropy derivative at $p=1/1024$ differs from $K/512$ by less than **0.0055 nats**, below 1%. This describes a deliberately pooled meter. Its normalization is per copy.

For both tests multiply the standardized sum by 640, round down and clip to signed 16 bits. For pitch $\delta=1/640$, the blank bin's negative log probability plus $\log\delta$ differs from the continuous score by at most $\delta |z|+\delta^2/2$ on a bounded bin. The outer bins start beyond 51 and every component mean has magnitude below 36. Their total probability is below $2e^{-112}$. Their corrected discrete scores have magnitude below 1400 by the first cell at each end. The continuous score has second-moment norm below 1000 by the Gaussian fourth moment. Cauchy–Schwarz gives total tail error below $10^{-17}$ in the difference.

For the pooled comparison the normalized shift $m$ has $m^2\le R=4K/512<2.6$ and $\mathbb E m^2=R/2$. The squared likelihood norm $\int(q/g-1)^2g$ is $\mathbb E[\cosh(mm')-1]$ for independent shifts by Gaussian integration and sign symmetry. The even series bounds it by $(\cosh R-1)/4<1.5$. Binning contracts this norm. Replacing the blank log probabilities by the reference log probabilities therefore costs at most $1.5p/(1-p)$ in the slope. The [tests](test_modular.py) integrate all 65,536 bins at four waits using logarithmic tails. No sample counts at this precision are claimed.

## Why an enclosing region needs another reading

The conserved price can be distributed positively. Write the delivery as $E=xd,\ B=yu$. Allocate fraction $t\in[0,1]$ of the mixed term to the electric contacts. Since $C^\top d=6u$, the mean contact and face contributions are
$$
 d_i^2\mathbb E[x^2-txy/3]/36,\qquad
 u_j^2\mathbb E[y^2-2(1-t)xy]/36 .
$$
They are nonnegative throughout this interval. Equal division gives 361 each in total. Proper spatial weights, physical strains and the complete supporting stress still need calibration.

Consider the joint commuting electric readings of any group containing the twelve contacts. The c5 covariance is a function of the face stiffness, and $d$ is its eigenvector. Thus the remaining electric readings after projection off $d$ are independent of $X$ on the Gaussian blank and unchanged by every delivery. They stay independent of $X$ in the mixture. Their inclusion adds zero entropy slope. This holds on the nondegenerate support of the readings, and for a code retaining the same sum with separate residual records. It does not cover a different joint quantizer, a record of the preparation or an interaction during the wait.

For nonnegative mass weights the [finite diamond bound](../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean) at least doubles the required first-law charge when the proper radius doubles. The same positive slope on both apertures misses by at least $K/3$ on one, or $K/3-0.042$ with the single-copy code bound. This comparison assumes a common normalization and fixed enclosed source. Neither the 12-contact sum nor adjoining every remaining electric reading supplies this radial weighting. Even a **signed** compact source cannot remove the discrepancy on three cuts. Outside its support the diamond kernel gives $s_R=aR+b/R$ for constants set by the total and second moment. Then $2s_R-5s_{2R}+2s_{4R}=0$. A constant score $K$ misses one prediction by at least $K/9$ regardless of the sign of the pressure contributions. This excludes a common fixed conversion of these enclosed electric scores. A cut-dependent modular weighting or measured response outside the first cut needs its own test.

The full oscillator has a further distinction. Its c5 vacuum is pure and a nonzero displacement has support outside that vacuum line. A finite logarithmic score on a measured quadrature cannot be substituted for a faithful modular generator on the full oscillator.

Run from RER with the archive mounted for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.modular
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Modular.lean")
~~~
