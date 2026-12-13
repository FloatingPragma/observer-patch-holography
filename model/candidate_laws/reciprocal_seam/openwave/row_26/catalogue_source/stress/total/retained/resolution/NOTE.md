# The same two readings give a smaller noise ellipse at every wait

**With the retained opening order and matched reference tours, the first voltage spreads out while the area of the two-voltage noise ellipse shrinks.** The two observers can recover the stationary work slope **25/1224** at any paired count from this area comparison and their reference covariance. The reference covariance itself can change with the wait.

[Preparation and stationary profile](../NOTE.md) · [Original comparison](../../../../../../row_27/catalogue_link/geometry/survey/aperture/NOTE.md) · [Calculation](read.py) · [Readings](readings.json) · [Checks](test_resolution.py) · [Finite determinant identities](Resolution.lean)

## Which voltages to compare

Use faces 77348 and 77458 from **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are calculated follow-ups using the archived contacts and the previously identified taps. Use the [matched placements](../../NOTE.md) and a common neutral blank. Compare the active sample alone or dilute to active fraction $0<\epsilon\le1$. On active copies choose service in arm $i$ with probability $1/6+t x_i$ and the tour reference with $1/6-t x_i$, where $x=(-1,0,1)$ and $|t|<1/6$. The reference draws its own [408 tickets](../readings.json). Retain the order pointer and all outcomes.

At any fixed c6 record count after launch, pair c2 advances by c3. On each fresh copy take the **two signed electric readings together**, 1360241594 toward 1360241595 and 1360241243 toward 1360241240, taps 10 and 23. Their peers use opposite signs. Include the stationary offsets. Leave pilots and exchange clocks off. Write the reference covariance at that count as $\Sigma_0=\left(\begin{smallmatrix}a&c\\c&b\end{smallmatrix}\right)$.

## What changes when the reference supplies the same moving field on average?

The H-minus-L voltage difference is $g=(-5/102,5/17)^T$. The retained service-minus-reference mean shift is $u=(-29/136,-15/68)^T$ at every wait. It is the restriction of the [stationary gradient](../NOTE.md). The common mixture mean has zero slope. The terms quadratic in the random launch increments cancel because each operation uses the same increment law in H and L. Thus the signed variation is $g u^T+u g^T$. With $W=25/1224$ and $z=t\epsilon W$,

$$
 \Sigma(t)=\Sigma_0+\frac{z}{85}
 \begin{pmatrix}87&-216\\-216&-540\end{pmatrix}.
$$

For comparison the ordinary parked reference at count one gives $u=(-1/6,-1/6)^T$ and the matrix multiplying $z$ is $\left(\begin{smallmatrix}4&-10\\-10&-24\end{smallmatrix}\right)/5$. The same work gives a different covariance response when the reference changes.

[Lean](Resolution.lean) checks the determinant expansion. Put $D=(87b-540a+432c)/85$. Then

$$
 \det\Sigma(t)=\det\Sigma_0+z D-\frac{93636}{7225}z^2,\qquad
 W=\frac{\det\Sigma(t)-\det\Sigma(-t)}{2t\epsilon D}.
$$

On opposite settings the quadratic term cancels. A nonsingular linear change of output units multiplies both determinants by the same squared determinant of that change. The fractional area comparison is invariant. The area $\pi\sqrt{\det\Sigma}$ refers to the unit covariance ellipse of the two voltages. This is an instrument resolution measure. No proper area or gravitational time dilation has been identified.

## Why the determinant sign survives every finite wait

The c5 blank covariance is fixed under the free step. The [measured contact projections](../../../joint/NOTE.md) give the second tap squared transverse norm $3/17$ and the two-tap stiffness block $\left(\begin{smallmatrix}20&-1\\-1&20\end{smallmatrix}\right)/19$. The blank covariance function on a stiffness $\lambda$ between zero and nine is $9\sqrt{\lambda/(1-\lambda/36)}$. It lies between $2\sqrt3\lambda$ and $6\sqrt{3\lambda}$. The lower bound gives $a>3.6$ and $a+b-2c>7.6$, since the covariance of the classical centres is positive semidefinite. Cauchy–Schwarz bounds the blank contribution to $b$ by $6\sqrt{3(3/17)(20/19)}<4.5$.

For a pure electric launch with zero magnetic mean, each moving electric amplitude is bounded by $2/\sqrt3$ times its initial value, by the [free multiplier](../NOTE.md). The maximum stationary starting voltage at the second tap is $234/204<1.15$. A transfer adds static magnitude $15/34$ and a moving field of initial squared norm $9(59/204)$. A tour adds only a moving field of initial squared norm 54. Project both moving fields onto the second tap using the norm $\sqrt{3/17}$.

| Active outcome at the reference | Weight | Upper bound on absolute second-tap mean |
|---|---:|---:|
| No tour or no transfer | 548/816 | 1.15 |
| Transfer | 204/816 | 2.40 |
| Tour | 64/816 | 4.75 |

Bounding the variance of the centres by their second moment gives $b<233859/27200<8.6$ even at full active fraction. Consequently
$$
 85D=303b-324a-216(a+b-2c)<-170.
$$
The determinant slope divided by the active fraction is below $-2W$. At $t=1/20$, $\epsilon=1/1024$ the difference of opposite determinants exceeds $3.98\times10^{-6}$ in magnitude. The same upper bound 8.6 holds for both variances at both settings. The class frequencies stay fixed, and the first contact has smaller offsets and smaller squared transverse norm $35/204$. Cauchy–Schwarz then gives $|c|<8.6$. An absolute error $e$ per covariance entry changes each determinant by at most $34.4e+2e^2$. Thus $e=4\times10^{-8}$ suffices to resolve the sign. This is a prediction for probability means. No corresponding sample bank was acquired.

## Check the final signal separately

Install the [77341 writer](../../../capacity/NOTE.md) on separate calibration copies. Its compact stationary support has zero voltage at both receivers. For any final count at least one, make a positive or negative circuit **just before the last free step**. Half the difference gives $(1,-1)/171$ independently of the preceding flight. A pulse sent at launch and left to propagate for the whole wait has a different transfer law.

For its signed unit circulation $w$, the added c4 quadratic price is
$$
 \frac{6+w^T(2E-hCB)}{36},
$$
where $C$ is face incidence and $E,B$ are the incident field means. The two signs average to $1/6$. Positive turns on a transferred opening after one and after two advances respectively cost $1/6$ and $3077/18468$. The replay uses $2E_n-hCB_n=E_n+E_{n-1}$. This checks a field cost only. There is no assumption that every letter costs the blank value or that the controller is free. The separate [two-pilot echo](../../../../../../row_27/catalogue_link/geometry/survey/aperture/NOTE.md) uses a different control and clock. Its return coefficient is not used here.

The independent test averages all branch and ticket classes at 65 counts on a finite spectral control. The uniform proof uses the measured local projections and spectral bound for every allowed completion. Run from RER with the adjacent Collider and mounted archive for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.resolution
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Resolution.lean")
~~~
