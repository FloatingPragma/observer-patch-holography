# Does a five-direction light survey measure the boundary cost?

**All five calibrated returns get stronger for the extra-work opening at mark 24. They get weaker at unchanged work.** Both outcomes disagree with treating this throughput as area in the [two stationary comparisons](../NOTE.md). Counting independent directions gives five in both cases. These are exclusions for particular optical rulers. They leave a proper area at fixed proper volume undetermined.

[Exact pilots and simulated means](readings.json) · [Chart replay](measure.py) · [Independent checks](test_optical.py) · [Scalar implications in Lean](Power.lean)

## The measurement

On fully enrolled Level 4, owners 0, 256, 512, 768 and 1024 keep the [ten-word opening](../../README.md). At their comparisons 8 and 16 one of the five rim contacts performs the same balanced exchange twice. Choose the contact uniformly on fresh copies. Use the same choice for both exchanges and average the **magnetic means** before squaring. Retain every outcome. The reference is the uniform diagonal mixture. Vary it toward either stationary preparation at unchanged word probabilities.

In separate trials owners 263, 519, 775, 1031 and 1035 illuminate faces 5, 155, 291, 427 and 3, respectively. Each receiver reads all five launch settings on its own clock. The [compact neutral stars](../../passive/NOTE.md) supply the routes on separate copies. The five circulation writes are orthogonal with equal squared norm six. As in the [two-encounter test](../../../../../../row_27/phase_source/stationary/revisit/NOTE.md) the comparison uses the derivative in incident amplitude at zero. Variable illumination, clock pairing by c3, the release chart and c5 preparation are supplied. The five columns are measured separately, so a linear combination can be formed offline.

At mark $t$ let $D_t$ be the matrix of received weak amplitudes when the exchanges are omitted. Fix this calibration before switching the source. For the active matrix $T_t$, count the distinguishable input directions by rank. Also measure the squared amplitudes after undoing the blank gains and mixing,

$$
 N_t=\sum_{j=1}^5\|D_t^{-1}T_t e_j\|^2 .
$$

The blank gives five units. Withhold any one launch and both its count and power sum fall to four. The receivers can thus distinguish a lost port. This defines a response to an installed aperture change independently of the material work. These are coherent transfer amplitudes. A geometrical étendue would need surveyed projected area, solid angle, spectral normalization and a flux correspondence on the proper ball.

## What changes

The columns are derivatives in the two mixture fractions, at the reference. The numerical slopes use the same simulated transfers as the two-encounter test. Marks 18 and 24 are the first return from the second exchange and the previous inversion mark at face 5.

| Reading | Extra work | Equal work |
|---|---:|---:|
| Required $\eta\,\dot A$ at fixed volume in nats | −0.00338750 | 0 |
| Change of rank near the reference | 0 | 0 |
| $N_{18}$ slope in calibrated power units | −1.86614 × 10⁻⁷ | −5.10968 × 10⁻⁶ |
| $N_{24}$ slope in calibrated power units | +6.88820 × 10⁻⁷ | −8.49052 × 10⁻⁵ |

The rank stays five near the reference because the response there is invertible. The mark-24 discrepancy survives **every nonzero positive weighting of incident directions** with the stated summed output power. Reversing the conversion sign still fails the equal-work test. In fact any differentiable scalar conversion of that power must have zero derivative to pass the control, and would then miss the first column. With one exchange alone the extra-work direction gives zero change. With two, the sign even depends on when the receivers read the pulse.

## Why the sign holds for every incident direction

Let $G_t$ map the five unit seam writes to the five receivers in the free c2 step. The overlap with an incoming loop at the exchange is given by the transpose of the same pilot divided by $\kappa=18$. The [two-encounter calculation](../../../../../../row_27/phase_source/stationary/revisit/NOTE.md#why-the-isolated-tests-miss-it) applies separately to each contact. The [rim rotation](../../../shell.py) equates their two signed transfer changes $a,b$ for charges 1 and 4. Set $Z=a+16b$, $Z_r=ra+16sb$ where $r=\exp(-\|d_1-d_2\|^2)$ and $s=r^{16}$. The two displacements differ and $0<s<r<1$.

**Include the ordinary scattering.** For a single sharp word the first balanced exchange writes a mean independent of the incident phase. After two exchanges, the probability of a net swap is the squared norm of a sum of two arms each of magnitude $1/2$. Their relative illumination phase is the signed write $q$ times the difference of the two incident pilots divided by $\kappa$. Cauchy–Schwarz bounds the derivative of the probability in relative phase by $1/2$. Multiplying by the write gives an ordinary second-current coefficient bounded by $q^2/(2\kappa)\le4/9$. The uniform mixture preserves this bound. Its coefficient $c$ is common by rotation. The ordinary return on contact 0–256 at face 5, mark 24 gives $c=-0.01234860$ after subtracting $D_{24}$ and dividing by $G_8(5,0)[G_8(5,0)-G_{16}(5,0)]$, where column 0 denotes that contact. The replay checks the ordinary traces through 24 at faces 5 and 155.

Suppress the subscript on $D_t$. The calibrated reference is $M=I+cB$ and the derivative is $ZP-(Z+Z_r)H$, with

$$
 B=D^{-1}G_{t-16}(G_8-G_{16})^\top/5,\quad
 P=D^{-1}G_{t-8}G_8^\top/(10\kappa),\quad
 H=D^{-1}G_{t-16}(2G_8-G_{16})^\top/(20\kappa).
$$

The factor five comes from the contact lottery. For an incident real direction $u\ne0$ put $p=(Mu)^\top Pu$ and $h=(Mu)^\top Hu$. The power slope is $2[pZ-h(Z+Z_r)]$. The replay computes the integer pilots with denominator $45^t$ and checks positive Schur pivots over exact fractions. At both endpoints $c=\pm4/9$ the symmetric part of $M$ is positive definite. At 24 the symmetric parts of $M^\top H$ and $M^\top(14H-15P)$ are positive definite. At 18 the symmetric part of $-M^\top H$ is positive definite. All these tests are affine in $c$, so the signs hold on the full interval. The [independent check](test_optical.py) clears the blank by congruence and recomputes leading minors by permutation sums.

* For extra work, $a=-16b$ and $b>0$. The slope reduces to $32b(r-s)h$, strictly positive at 24 and strictly negative at 18.
* At equal work, $a=-b$ and $b>0$. At 24 the slope is $2b[15p-(15-r+16s)h]<0$ since $15p<14h$ and $h>0$.

[Lean](Power.lean) verifies these scalar implications and the stationarity mismatch from the stated signs. The pilot calculation and optical reduction are separate. The sign result uses the exact identities of the [two prepared directions](../../LIGHT.md), conditional on the specified propagation and overlap assumptions. The tabulated sizes use rounded inputs and have no sampling guarantee.

**Remove the scattered signal as a control.** For each known contact $e$, project the received amplitudes perpendicular to the two columns $G_{t-8}(:,e)$ and $G_{t-16}(:,e)$. They are independent at both marks. Three independent output directions remain and reproduce the blank exactly for arbitrary currents at the two appointments. Counting only these directions also misses the required deficit. This test separates a change of emitted amplitude from a change of transmission in the retained channels. It cannot detect a change in the removed directions.

The [stationarity theorem](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean) still requires an independent proper boundary identification and stress calibration. The test above supplies neither a three-dimensional volume match nor a rule equating an isolated pulse sample to area. Its failure does not require measuring the small gravitational contraction directly.

## Replay

The archive is release 20261203-electric-seams-v1, Level 4, seed 2026120113, manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The archive supplies the chart. The readings are simulated. From RER with the sibling Collider and Lean dependencies available run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.calibration.optical
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/calibration/optical
python -B -m "$m.measure" --verify
python -B -m pytest -q -p no:cacheprovider "$d/test_optical.py"
f="$PWD/$d/Power.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
