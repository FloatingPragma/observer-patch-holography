# What changes when the observers pool their histories?

**Two identical electric probes can cost less to distinguish in the presence of a hidden pulse. Reverse just one probe and the change vanishes exactly.** This works with the original signed source, with no assumption of a Gaussian distribution of launch amplitudes. It identifies information shared across the disk. A change of local clock rates multiplying the face energies would have survived the reversal. The result tests one proposed clock, leaving other reconstructions of proper time and volume open.

[Design](DESIGN.md) · [Calculation](rate.py) · [Readings](readings.json) · [Controls](test_pooled_rate.py) · [Scalar implications](Pair.lean) · [Measured currents](../moment/NOTE.md)

## The comparison

Use [the same closed tour, blank and supplied smooth launch](../NOTE.md) at the origin, with occupancy $p$ and both signs equally likely when occupied. Compare ages 0 and 6 for the tour, 0 and 2 for the smooth launch, on the same paired counts. Use independent copies. The annulus alone still sees the blank. The two observers at $x=(8,0)$ and $y=(-8,0)$ now pool with the interior observers of either cut, after they can exchange their records.

Give either observer one extra electric circulation on a calibrated copy. Compare $x$, $y$, both together, and both with one reversed. A unit probe shifts the raw electric stream by one at its face. Its work is $1/18$. For either pair the work is $2/18$, since they share no edge. The free reply on the probed face one step later changes by $-2$ in raw flux per positive unit, independent of the interior source. The probe can be applied as a Weyl displacement of the local reports. Implementing it as a charge tour requires the corresponding preparation interval or a calibrated replay. There is no assumption of an instantaneous tour on a freely evolving board.

For each reference ensemble $\rho$, ask how distinguishable a probe $u$ would be from that reference, in nats. On the [conditional canonical record algebra](../../NOTE.md), with the commuting total flux held fixed, this gives

$$
 M_\rho(u)=D(W_u\rho W_u^*\Vert\rho)
 =\langle-\log\rho\rangle_{W_u\rho W_u^*}
 -\langle-\log\rho\rangle_\rho .
$$

This is a prediction from the calibrated records, with access to the specified quadratures on fresh copies. No direct entropy meter or universal clock is assumed. Subtract the cost on the blank $\sigma$ to get $\Delta M$. The reference changes here. The earlier entropy slope instead uses the cost **of the source** against the fixed blank. Never infer an arrival time from either cost without proving that identification.

## A finite test of locality

The half turn interchanges the two probes. More generally, average over all twelve disk symmetries. Orbit averages of $q$ and sums of $P$ form one canonical sector after removal of the total flux. The orthogonal angular contrasts commute with it and have no blank cross covariance with it. The Gaussian blank therefore factors. The compact source displacement $d$ belongs entirely to the first sector, and randomizing it preserves the product with the unchanged contrasts. This applies even when the mixture itself is non-Gaussian. Relative entropy adds on products.

For completeness the conditional blank is faithful on **all** these finite modes. A null direction of the conditional uncertainty matrix would lift by the Schur complement to a null combination of local $q$ differences and fluxes including the total. Write $a,b$ for the Fourier polynomials of their weights, $a(0)=0$. The blank symbols on every nonconstant mode satisfy $2Q=\sqrt{(36-\lambda)/(36\lambda)}$ and $4QP=1$. A null combination requires $(36-\lambda)a^2+36\lambda b^2=0$, also valid at zero. Each coordinate of a face is at most 18 in magnitude here. The Laurent polynomial has width at most 74 per axis, below either period. Vanishing on the grid makes it an identity. At a generic second Fourier variable $y$, $\lambda=6-y-y^{-1}-(1+1/y)x-(1+y)/x$ has simple nonzero roots in $x$. The two terms have incompatible orders of vanishing there unless both polynomials vanish.

Let $\bar u$ denote the orbit projection of either probe. Only this projection contributes to the **change**. It is zero for the difference and $2\bar u$ for the sum. Consequently

$$
 \Delta M(x)=\Delta M(y),\qquad
 \Delta M(x-y)=0 .
$$

Here $x,y$ in the arguments denote the unit probes. The results also hold for the difference of two ages. For a local quadratic energy with any change in lapse at the two disjoint probes, the latter reading should be the sum of the two single changes. Even an unknown common gain cannot reconcile those predictions for a nonzero change. With error $\epsilon$ allowed in additivity the magnitude of each single change is at most $\epsilon/2$. For a local calibration injection of $1/32$ times the work, either pair detects $1/288$. In the presence of an additional pooled quadratic response $m$ per single probe, the two readings $2h+4m,2h$ recover the local gain $h$ separately.

## Why the signed mixture really changes the price

Here is a strict inequality that avoids assigning the signed mixture the entropy of a Gaussian. Work in the invariant sector. Write $G$ for the blank Gibbs matrix and $b=u^TGd$. For any $p>0$ in the signed experiment, **$b\ne0$ implies $\Delta M(u)<0$**.

Keep an extra classical label $s=+1,-1,0$ with the stated weights $w_s$, omitting zero weights. The reference blocks $R_s$ are $w_s$ times the blank displaced by $sd$. The numerator blocks $T_s$ add $u$ to that displacement. With labels the relative entropy is $M_\sigma(u)$. Forgetting labels can only decrease it by [monotonicity on separable Hilbert spaces](https://arxiv.org/abs/1512.06117).

To see strict decrease, choose the ordering of signs so $b>0$. Transfer $\epsilon P$ from $T_-$ to $T_+$, with $P$ the rank-one projection on the blank oscillator ground vector in Williamson coordinates. The sum of numerator blocks stays fixed. Both $C_s=\operatorname{tr}(PT_s^{-1})$ for $s=\pm1$ are finite as quadratic forms. Each oscillator gives Poisson weights of a coherent vector against inverse thermal eigenvalues growing geometrically, and there are finitely many modes. Thus $P\le C_s T_s$ and a small transfer preserves positivity.

Writing $\delta$ for this block perturbation, the change in labelled relative entropy equals
$$
 \operatorname{tr}\delta(\log T-\log R)+D(T+\delta\Vert T)
 \ \le\ -2\epsilon b+\epsilon^2(C_++C_-).
$$
Indeed $\log T_s-\log R_s$ is $u^TG(\hat r-sd)-u^TGu/2$ in canonical variables $\hat r$. For normalized operators $A,B$, diagonalize each separately. The joint weights $a_i|\langle i|j\rangle|^2$ and $b_j|\langle i|j\rangle|^2$ have classical relative entropy $D(A\Vert B)$. Applying $\log x\le x-1$ bounds it by $\operatorname{tr}[(A-B)^2 B^{-1}]$ whenever that form is finite. This gives the displayed remainder. Apply monotonicity to the perturbed pair and choose $\epsilon$ sufficiently small. The decrease persists at quadratic order for weak probes $tu$ by scaling the transfer with $t$ and using local boundedness of $C_s$ at fixed occupancy.

The [replay](rate.py) checks that the blank cross coefficient excludes zero with over 50 bits of relative precision at every tabulated site and age. For example at period 384 on cut 8 at site 8 the tour gives $+9.06\,10^{-5}$ initially and $-2.37\,10^{-4}$ at age six. Both give strictly negative cost changes against the blank. The same proof applies to the doubled projection. It supplies no finite signed magnitude or ordering between ages. [Lean](Pair.lean) checks the scalar loss, locality and calibration implications. The operator argument above is analytic.

## Size on a second preparation

For a numerical magnitude draw **one** centred normal amplitude of variance $p$ for the whole pulse. This is a supplied preparation. It has the same work and covariance as the signed launch, hence also the same initial entropy slope. A linear reading with unit-launch shift $a$ instead has fourth cumulant $p(1-3p)a^4$ on the signed launch and zero here. Only in the Gaussian calculation do we infer that the equal pair gives exactly four times the single change.

For $A_t=V+it\Omega$ with blank covariance $V$ and canonical commutator matrix $\Omega$, the [Gaussian Gibbs formula, equations 5–6](https://arxiv.org/pdf/1507.01941) gives
$$
 G=\int_{-1/2}^{1/2} A_t^{-1}\,dt,\qquad M_\sigma(u)=u^TGu/2 .
$$
In a Williamson mode the integral is $\log[(\nu+1/2)/(\nu-1/2)]I$. Add $pdd^T$ and invert the rank-one update. Then
$$
 \Delta M_p(u)=-\frac p2\int_{-1/2}^{1/2}
 \frac{|u^TA_t^{-1}d|^2}{1+p\,d^TA_t^{-1}d}\,dt .
$$
Use $V=\operatorname{diag}(X,Y)$ and the spectral projectors of $XY$ with Arb at 140 digits. The upper-left block of $A_t^{-1}$ is $Y(XY-t^2 I)^{-1}$ and the upper-right is $-it(YX-t^2I)^{-1}$. Reduce to real residues before binary64 quadrature. The independent [19-face test](test_pooled_rate.py) retains all angular sectors and diagonalizes the complete updated matrix with the mixed blocks.

For a single unit probe at site 8 at period 384 and $p=1$ the changes relative to the blank are in nats.

| Source | Cut | At launch | Later |
|---|---:|---:|---:|
| Tour, six counts | 8 | −0.000000291824 | −0.000000481604 |
| Tour, six counts | 16 | −0.000130613 | −0.000152409 |
| Smooth, two counts | 8 | −0.0000532275 | −0.0000571087 |
| Smooth, two counts | 16 | −0.00521336 | −0.00520728 |

For the smooth pulse even the sign of the change **between ages** depends on who pooled their records. This repeats at both periods and all three variances. These are model calculations, with no finite-sample resolution claim. The replay integrates in $v=-\log(1-2|t|)$ beyond $-\log(\min(\nu^2-1/4))+59$ and compares orders 16 and 24 on intervals of length two. For finite $p$, Cauchy–Schwarz bounds the omitted magnitude by $e^{-v_{\rm end}}u^T(A_{1/2})^{-1}u/2$ for these electric probes. Agreement is a numerical check. Near-pure modes can make the recorded tangent at zero enormous. Do not extrapolate it to finite occupancy.

The records can carry joint information before any local rim signal arrives. Neither observer can read that information alone. This test rules out identifying the entire change of this generator with a local clock multiplier on the specified face probes. It leaves open how an observer would calibrate a spatial volume from the same history or a clock after reconstructing a bulk.

Run from RER with NumPy, SciPy and python-flint.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.pooled
python3 -B -W error -m "$m.rate" --verify
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/pooled
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Pair.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
