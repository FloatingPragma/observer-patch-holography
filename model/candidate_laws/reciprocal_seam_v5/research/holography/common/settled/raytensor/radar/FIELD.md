# Recover the directed Ricci response without sharing clock units

**2b · Conditional result.** At one event the [24 directional radar readings](ISOTROPY.md) determine the dimensionless tensor
$$
 J=\frac{12}{\mathcal R}\operatorname{Ric}-3\eta
$$
in an orthonormal frame when the four shared planes have nonzero curvature and the scalar curvature $\mathcal R$ is positive. Each observer can use a different unknown clock scale. The [fresh central reference](../coincidence/CENTRE.md) predicts $J=(zE/7)P\otimes P$ for the sharp signal under the stated calibration. The same radar data predict what one observer should find from opposite light returns. The limiting X to Y ratio is **$3/4$** for this source, even with additional Weyl curvature.

**2a · Evidence.** For [v5 Level 202, job 20261216-v5-r13952-02](../../../../../../cloud/receipts/level202-r13952/manifest.json), shot 0, fork 204, the manifest has SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The existing [equal-gain follow-up](../matter/EQUAL.md) and [opposite-light forecast](../../../../../../openwave/row_27/opposite_light.md) concern simulated source comparisons after the archived opening. The [tests here](test_field.py) verify the source receipt and use synthetic curvature tensors. Neither optical experiment has been identified on the archived fork.

## Use the radar data before specifying the source

Measure the [two launches](COMMUTATOR.md) with immediate replies along each registered bearing $e$ for each meeting observer $n_i$. In that observer's display units the limiting comparison is $d_i(e)=-\lambda_i^2R(n_i,e,n_i,e)$ with an unknown positive proper-time rate $\lambda_i$ common to its bearings. Directions in different frames must refer to the same event and matched tetrads. The display rate may change between preparations.

1. Use the [four shared boost planes](ISOTROPY.md#compare-two-views-of-the-same-plane). Divide each moving row by the ratio of its shared-plane reading to the corresponding rest reading. This removes $\lambda_i^2/\lambda_0^2$. Opposite signs reject the matching. Vanishing shared planes require another calibration.
2. [Decode](isotropy.py) the twenty independent readings and the cyclic relation to recover $\widetilde R_{abcd}=\lambda_0^2R_{abcd}$. In the orthonormal rest frame $\eta=\operatorname{diag}(-1,1,1,1)$ compute
$$
 C_{bd}=\sum_a\eta^{aa}\widetilde R_{abad},\qquad
 \sigma=\sum_b\eta^{bb} C_{bb}.
$$
3. For $\sigma>0$, return $12C/\sigma-3\eta$. This is $J$ above. No nominal strength, drive sign, polarization or field equation enters the decoder. For $\sigma\le0$ this positive-radius calibration fails. Ricci components in rest display units still exist.

For example, the entries used below are $C_{0X}=\widetilde R_{2021}+\widetilde R_{3031}$ and $C_{0Y}=\widetilde R_{1012}+\widetilde R_{3032}$ with $0,1,2,3$ indexing time, X, Y and Z. The Weyl tensor has zero Ricci contraction. It can change individual radar readings without changing this result. The full curvature reconstruction can examine that part separately.

## Which source is tested

Keep H's original active or blank action journal. A,C use the [fresh central score](../coincidence/CENTRE.md) only for geometry. The common gain is $d=7/128$, the drive is $E=\pm d^2/36$, and $z=\sqrt 2\beta$ uses the [reference rate](../coincidence/PROOF.md), ideally $4/(3\pi)$. For the sharp preparation, $P=(1,3/5,4/5,0)$ is a **covector**. The centred opening has vanishing gradient at the origin. Its Hessian gives the intrinsic half scalar curvature excess $zE P(n)^2/7$ in each calibrated cut. With common unit normals and vanishing or corrected extrinsic terms, [Gauss and the ten-normal comparison](../coincidence/Agreement.lean) give the central prediction in radius units $a$,
$$
 S=a^2G+3\eta=(zE/7)P\otimes P .
$$
The [smooth representative](../centred/README.md) realizes this at the common event. The physical identification of the cuts is a hypothesis. The sign of the drive and orientation of the axes must be retained through the comparisons.

Since $P$ is null, $\operatorname{tr}_\eta S=0$, so $a^2\mathcal R=12$. It follows that $J=S$ exactly at this event. Test **all ten** independent entries of the recovered $J$ against the externally calibrated tensor. A direction check alone leaves the amplitude open. For $J_{00}\ne0$ the proposed tensor also requires
$$
 \widehat u_j=J_{0j}/J_{00},\qquad
 |\widehat u|^2=1,\qquad J_{ij}=J_{00}\widehat u_i\widehat u_j .
$$
The signed amplitude should be $J_{00}=zE/7$, about $\pm5.03691\cdot10^{-6}$ at the ideal rate. The inferred direction uses the lower-index convention of the light comparison.

**What dividing by the trace leaves open.** For general $S=a^2G+3\eta$, put $\tau=\operatorname{tr}_\eta S$. Then $a^2\mathcal R=12-\tau$ and
$$
 J=\frac{12}{12-\tau}(S-\tau\eta/4).
$$
Thus $A P\otimes P+B\eta$ gives the same normalized reading as $A P\otimes P/(1-B/3)$ for $B<3$. The zero trace of $J$ is automatic. Recovering the Einstein response in radius units requires independent knowledge of trace-freeness with the stated background, or an independent radius measurement in the same units as the curvature. Determining a physical coupling from the action still requires the [proper duration, volume and area conversion](../SCREEN.md#the-remaining-physical-comparison). Normalizing each drive separately can hide a change in their common curvature scales.

## Optical cross-check and controls

For a geodesic observer the [opposite-light test](../../../../../../openwave/row_27/opposite_light.md) compares the fractional delay $D_X$ of opposite X pulses with the mean sideways bearing $B_X$ of the other four returns. At matched beam radius $r$ each has leading term $r^2\operatorname{Ric}_{0X}/3$. The bearing-only version matches reception dates instead. Where $\operatorname{Ric}_{0Y}\ne0$,
$$
 \lim_{r\to0}\frac{D_X}{D_Y}
 =\lim_{r\to0}\frac{B_X}{B_Y}
 =\frac{C_{0X}}{C_{0Y}}=\frac34
$$
on the sharp prediction. The first three quantities agree geometrically on the same event without the trace assumption. The last equality tests the source. At ideal gain the coefficient of $(r/a)^2$ is $\pm1.67897\cdot10^{-6}$ times the associated component of $u$. The existing [source bounds](../../../../../../openwave/row_27/opposite_light.json) give $[.7455,.7542]$ rounded outwards. Sharing a discard coin would give $[.1869,.1881]$ under the same decoder. Independent fair input is consistent with zero mixed flux, leaving its ratio unresolved.

The exact controls use the ideal $z$ rounded to twelve decimal places. They assign squared rates $(3,3/11,7,29,2)$ to the five frames and take their reciprocals on reversing the synthetic drive. Adding opposite mixed Weyl entries changes radar inputs and leaves recovered Ricci unchanged. A Y-only source has ratio zero with a nonzero denominator. Reversing just the X orientation gives $-3/4$. Reversing the overall drive leaves $3/4$ intact and reverses both leading optical signs. Doubling the expected amplitude also preserves the ratio and fails the full tensor comparison.

**Resolution.** Let each calibrated input to the twenty-row inverse have absolute error at most $\delta\lambda_0^2/a^2$, including shared-plane calibration and extrapolation. The [exact inverse row sums](test_field.py) for $C_{0X},C_{0Y}$ are $740/51$ and $987/92$. The largest row sum for Ricci entries is $7553/153$ and that for $\sigma$ is $482996/3519$. Propagate these intervals through the positive trace and require denominators bounded away from zero. At ideal gain, $\delta=5\cdot10^{-10}$ would bound the optical ratio error by
$$
 \frac{(740/51+(3/4)(987/92))\delta}
 {(4/5)|zE|/7-(987/92)\delta}<.00281.
$$
This is a sufficient target on the calibrated limits, separate from source sampling uncertainty. No clock with that resolution is asserted.

Run from the repository root.

    r=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.radar
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$r.test_field"
