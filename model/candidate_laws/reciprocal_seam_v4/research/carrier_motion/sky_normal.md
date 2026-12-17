# Can three charged probes find a local wave normal?

**A booked incoming colour gives a clear normal reading. The pulse sent from the catalogue source changes two independent components and has zero normal reading at every stop.** Imposing one translated transverse plane wave on those vector readings would predict equal first activity at the three neighbouring holders. Their measured stops differ by one.

[Front and transfer](sky_bearing.md) · [Stock Gram calibration](sky_orient.md) · [Field meter](phase_order.md#does-one-field-write-use-the-same-price) · [New counts](sky_normal_tapes.json) · [Reader](sky_normal.py) · [Results](sky_normal.json) · [Checks](test_sky_normal.py) · [Finite identities](SkyNormal.lean)

## 2a · An independent charged detector

Use release `20261203-electric-seams-v1`, Level 202, run `level202-r13952`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the windows and signed source placements. These are simulated follow-ups. Hold the ten-face exterior as in the [electric replay](sky_signal.md). Match each receiver's twelve local field writes to the launch under the same correspondence as the front test. Each detector exposure uses a fresh copy and one additional field interval.

| Original three-thirds write | First receiver | Second receiver |
| --- | ---: | ---: |
| 1358954742 to 1358954748 | 1358954730 | 1358954733 |
| 3740017086 to 3740017087 | 3740017061 | 3740017069 |

Prepare a colour at each of the three neighbours of a vacant receiver. Their unit charges balance one fixed lower. Three other positive singles balance the source double. Compare the change from the first to the second source placement. Use the opposite initial placement and reverse the change for the sign control. The preparation isolates the two sharp electric outcomes. Their occurrence rates are outside this comparison. All spectator moves and the compensating paths are supplied. The prepared packets have a common moving background and two independent canonical Gaussian quadratures per face, each with variance nine.

At each gateway separately compare doing nothing with sending the colour in and undoing that exchange after one field interval. For the opposite probe polarity, prepare a colour at the centre and three empty neighbours before launching, parking the other two colours one step beyond their leaves. Book the outward and return exchange. Both preparations keep their own background fixed between the signal and reference copies.

Use coherent control, stable arm phases and the [split field action](../../openwave/joint_field/ACTION.md). For a booked outward electric shift $q=\pm1$ the two plus frequencies give $Z=(2P-1)+i(2Q-1)$. The common magnetic operation commutes with the return translation. An incoming electric reading $E$ contributes the phase $-\alpha(2qE+q^2)$ with $\alpha=1/108$. Thus a shift $x$ of the incoming distribution gives

$$
 Z_{\rm pulse}/Z_{\rm ref}=\exp(-2i\alpha qx).
$$

This cancellation works at nonzero visibility for any common translated distribution. The apparatus propagates both copies and integrates both arms. It never sends the electric readings or the predicted shifts to the reader. The same recorded counts implement the signed and opposite-polarity checks. Interference requires that no earlier record distinguish the arms.

## What a normal signal would look like

Write $P_i$ for the unit vectors recovered by the independent stock survey and $P_i\cdot V=x_i$ for the three inferred changes. Their Gram matrix has common off-diagonal $-g=-1/\sqrt5$. Put $c=\sqrt{(1-2g)/3}$ and $H=(P_0+P_1+P_2)/(3c)$. Then

$$
 H\cdot V=\frac{\Delta Q}{3c}.
$$

Each oriented face update increments one outward arm and decrements another. The sum records just the local charge change. Equivalently the product of three equal-polarity phase ratios is $\exp(-2i\alpha q\Delta Q)$. This statement uses a translated input and full aperture. Arbitrary unrelated distributions need not give the same product.

At stop three keep the pulse on. Deposit one of the three colours at the centre, in turn on each arm, booking the other two to empty parking sites before the next field update. Read the three arms with reversed probe polarity. To join the two meters divide each fringe by that meter's zero-wait return. The Gaussian characteristic factor is positive and real. Subtract the known $q^2$ phase before differencing. This absolute comparison uses the packet assumption and no phase wrap. The three deposit vectors reconstruct the identity matrix of unit changes. All twelve normal controls agree with $1/(3c)=1.7769014$ within $.000008$.

| Comparison across four receivers | Recorded bound |
| --- | ---: |
| Maximum signed discrepancy against the earlier electric records | $3.14\,10^{-6}$ thirds |
| Maximum disagreement of the two polarities | $4.28\,10^{-6}$ thirds |
| Maximum normal magnitude on the distant pulse | $7.56\,10^{-6}$ |
| Peak planar magnitude at each receiver | above $.382$ |
| Minimum visibility | above $.996$ |

**Resolution.** With sampling seed 2026121601 and $2^{52}$ binomial attempts per setting, take an absolute frequency radius $7.5\,10^{-8}$. Allow $2\,10^{-12}$ for numerics. A Hoeffding union bound over 2,424 quantities is below $5\,10^{-19}$ under that allowance and the sampling law. The numerical allowance is checked by comparing quadrature with the analytic Gaussian result. This is a floating point check. At visibility at least $.93$ the phase-ratio error gives electric radius $\arcsin(2\sqrt2\cdot7.5\,10^{-8}/.93)/\alpha<.000025$. The corresponding normal radius is below $.000134$, twice that for the two absolute comparisons. Stock calibration, arm stability and clock matching are separate premises. The generator checks that all incoming means have magnitude below 25 for phase unwrapping.

## 2b · Can one common bearing explain the timing?

At stops two and three the first two projections have a measured determinant separated from zero even after propagating the above error. The [independent electric records](sky_signal_arms.json) give magnitude exactly $1/6561$ at every aperture. These two vectors span the plane orthogonal to $H$. If both electric vectors were transverse to one wave bearing, it would be $H$ or $-H$.

Take the measured material arms as equal unit steps. With the same speed and aligned clocks, a translated waveform with either bearing would have the same delay on each arm because $P_i\cdot H=c$. The [earlier local records](sky_bearing_tapes.json) compare first nonzero electric changes on the complete three-port measurements at the neighbouring holders. In increasing peer order the relative stops are $(0,0,-1)$ at both first receivers and $(0,0,1)$ at both second receivers. The best constant fit has maximum error at least half a write. A detector missing a component, unequal calibration delays or a varying waveform falls outside this implication.

The result excludes one direct transverse plane wave for the whole measured response on these material steps. It allows a superposition, a field near a localized source and the projected current reconstruction on separately calibrated patches. The normal signal in the deposit trials measures an incoming charge. The measurement supplies no extra bearing or angular weight for the distant pulse.

## Replay

From the research checkout run the following.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_normal_tapes.py --rer . --verify
.venv/bin/python -B -m "$m.sky_normal" | cmp - "$d/sky_normal.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_normal.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SkyNormal.lean")
~~~
