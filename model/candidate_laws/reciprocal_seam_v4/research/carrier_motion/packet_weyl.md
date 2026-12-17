# Do the late electric reports predict ordered Maxwell measurements?

**Yes on the same nine-launch mixture family.** P and W each predict 1080 real quadratures on ten unknown preparations from eight late electric means per trial. Four complex ordered readings suffice in the other direction. Each home recovers all nine nonnegative launch weights within .000969 and predicts every one of its 520 exterior readings at stops six and ten.

[Exterior measurements](packet_returns.json) · [Earlier reconstruction](packet_map.json) · [Maxwell instrument](light_weyl.md) · [New counts](packet_weyl_signs.json) · [Reader](packet_weyl.py) · [Predictions](packet_weyl.json) · [Independent calculation](packet_weyl_audit.py) · [Audit](packet_weyl_audit.json) · [Controls](test_packet_weyl.py) · [Finite identities](PacketWeyl.lean)

## 2a · One preparation and two instruments

Use release `20261203-electric-seams-v1`, Level 202, run `level202-r3000`, seed 2026120202. The manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [exterior trial file](packet_returns.json) has SHA-256 `f4a46be91927409f3925fed6b67c322e9d41d7d3f2b5abeb6755b2c39cd6bd51`. Contacts and orientation are archived. Ordered sign measurements are simulated follow-ups on fresh copies of those ten preparations.

Choose an initial site with probability $p_i$ on P,K,V,W,X,H,Y,Z,T. Each packet is an incoherent mixture of the nine launch preparations. Each pure launch undergoes coherent charge and field evolution through the same five visits, including returns and all intermediate exchange times. No path mark is applied. Retain the strict lottery after visit two with changes zero and +3 equally likely, leaving the source answer unread. The strict displacement vanishes on all exchange inputs up to visit five and therefore multiplies each Weyl characteristic by $(1+\exp(i\Delta))/2$, where $\Delta$ is the displaced test phase. Both apparatuses retain this mixture.

P (1549354416) and W (1549354392) use their own matched stop records. After the fifth visit the inner receivers run [the five-packet instrument](light_weyl_plan.json). On separate copies park the charge after that visit and use the [exterior panels](outer_echo.md) at stops six and ten. The [split action](../../openwave/joint_field/ACTION.md), repeatability, chart and unit step, source timing, matching, coherent pulse access and packet registration remain supplied. The comparison uses no elapsed time inferred from an ordering alone.

The generator `science/paired_space/packet_weyl_signs.py` propagates all nine coherent releases. It uses the preparation key only to prepare the new trials. The reader's input consists of the calibration columns and the unlabelled signs. The launch key enters a separate check after the predictions.

## Four complex expectations

For $W(A)=\exp(iA)$ use the ordinary and conjugate packets $F,F'$ registered at P,V,W,X,T, with the unit test delay at T. Measure
$$
 \langle W(.38 F_i)W(.10 F'_j)\rangle
$$
for all 25 pairs on pure launch copies. Real and imaginary parts use separate cohorts. Keep reversed order and two three-pulse products out of calibration selection. For a set of four pairs form a real eight-by-nine table, subtract the first column from each of the other eight and maximize the smallest singular value over the 12650 choices. Both homes select **P,P′ · V,W′ · V,X′ · T,V′**. Their smallest singular values exceed .0004136. With only three complex expectations and normalization there is a nonzero null direction. Small positive and negative perturbations of the uniform distribution preserve all reported readings. The [test](test_packet_weyl.py) constructs such a collision and distinguishes it by the fourth pair. This is minimal on the unrestricted mixture simplex for linear expectations, allowing both quadratures per setting.

The two reserved products use $X,T,W'$ at strengths $(.32,.28,-.06)$ and $P,V,P'$ at $(.27,-.29,.08)$. Both orders are measured. The first preparation at P gives a predicted imaginary part of −.031330 for P,P′ and +.034213 in reverse. A detector that equates the two orders fails in at least one component for every one of the 27 products on all ten mixtures at each home. The [loop measurements](light_weyl_signs.json) predict the phase ratios independently of the starting packet.

## 2b · Two directions of inference

Use the eight late rows chosen by [the exterior calibration](packet_map.py). In either direction denote the eight measured differences of calibration columns by $A$, the corresponding input trial minus the first calibration column by $y$, and the rounded left inverse by $L$. For the true non-reference probabilities $x$, positivity and normalization give $\|y-Ax\|_\infty\le2\epsilon$ at input allowance $\epsilon$ per entry. Every true input matrix has full rank since $\|I-LA\|_\infty+16\epsilon\|L\|_\infty<.00528$. Directly check this inequality on the integer measurements, with inverse rounded to $10^{-10}$.

For an output calibration row $b_0$ and its eight differences $b$, predict $b_0+bLy$. The discrepancy against the separately measured output with per-entry allowance $\eta$ is bounded by
$$
 \max_i |[b(LA-I)]_i|+2\epsilon\sum_i |(bL)_i|+2\eta.
$$
The first term uses $\|x\|_1\le1$. Applying the bound directly to each composed row preserves cancellations. For a launch probability use the corresponding unit row and $\eta=0$.

| Instrument used | Forecast per home | Largest gap across both homes | Largest allowance |
| --- | --- | ---: | ---: |
| Eight late means | 1080 real packet quadratures | .0000000102 | .000000335 |
| Four complex comparisons | 520 exterior means | .00000148 | .000198 |

The inferred launch weights from the two inner instruments agree within .00000742. This correspondence exchanges statistics of the specified preparations. Predicting both orders from late means does not implement two noncommuting operations on those exterior channels. Access to arbitrary incoming fields, measurements on individual copies and a passive angular propagation law are separate questions.

## Accuracy and replay

Use the earlier exterior allowance $5\cdot10^{-9}$. For each new sign mean $2^{58}$ trials give simultaneous radius $2\cdot10^{-8}$ at risk below $10^{-18}$ over 4104 settings by Hoeffding. Use $10^{-7}$ overall. The [earlier analytic bound](light_check.py) on each six-node integral is below $6\cdot10^{-9}$ per terminal. The [all-launch bounds](packet_audit.json) and combined packet norm below one keep every word in its domain. Sum over at most nine terminals. The remaining allowance includes numerical evaluation and probability rounding. The [independent calculation](packet_weyl_audit.py) uses simplex moments, the ordered vacuum product and signed incidence. Across the four selected pairs and both triples in both orders, its 216 complex pure-launch comparisons differ from the counts by less than $6.24\cdot10^{-9}$. This is numerical verification with sampling error conditional on the simulator.

From the repository root, with the run mounted for the first step, replay with

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/packet_weyl_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.packet_weyl
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.packet_weyl_audit
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_packet_weyl.py
```

