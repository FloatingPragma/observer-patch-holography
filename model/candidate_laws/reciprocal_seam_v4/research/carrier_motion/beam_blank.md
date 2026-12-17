# Could the fifth write carry the area comparison on blanks?

**The independent clock protocol gives zero response.** Even a future joint test finding that the fifth trigger is independent of the source detector would leave both signs possible for a reading of the clock's two sectors. Pair 24 at write three would separate the two controls. Neither sector yet has a measured area.

[Calculation](beam_blank.py) · [Numerical record](beam_blank.json) · [Independent matrix checks](test_beam_blank.py) · [Three light-cone cuts](beam_link.md)

## 2a · What can be compared?

Use [Level 202, radius 13,952](../../openwave/slice202/receipts/level202-r13952/manifest.json), release `20261203-electric-seams-v1`, seed 2026120202, group 4077605815, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive gives placements. This calculation reuses simulated follow-up rates and a field forecast. The receipt identifies each input by digest.

* The [neutral pilots](../../openwave/row_28/pair_chart.md) label homes 1359201938, 1359201939, 1359201950, 1359203431, 1359201945, 1359203430 by 0 through 5. Use field 0, three lowers at 1,4,5, two uppers and a vacancy at 0,2,3 and the same exterior. Alternate (02,45) and (01,24,35) on fresh preparations. Count local continuing writes, including waits. At a chosen stop record whether both homes are neutral with odd exchange sign. Keep every trial. The fifth write on 24 fixes the [trigger calibration](../../openwave/row_26/two_tails.md).
* The [beam](../../openwave/row_26/null_beam.md) uses separate colour guides, E and D at 1538 through 1541, two continuing writes per sweep. The [matched counter](../../openwave/row_26/matched_count.md) is supplied on the limiting scalar field. Its blank probability of one or more counts is \(q=.1188269329\). Call that event \(C\). Neither a matched count on the finite sign tapes nor a joint count with the neutral clock is in the data.

For the neutral pilots write \(X=(m,\mathbf r)\) with \(0\le|\mathbf r|\le m\le1\). The uniform mode has weight \(1-m\). The two orthogonal modes have block \((mI+\mathbf r\cdot\sigma)/2\). A stop with pilot row \((k,\mathbf v)\) has probability \(km+\mathbf v\cdot\mathbf r\), since the odd detector annihilates the uniform mode. The four stops of 24 at writes 3, 5, 7 and 9 span all four active coordinates with smallest singular value .009857. With the identity these effects generate \(\mathbb C\oplus M_2\) on the three launch modes. The two central projections distinguish uniform and active. Only their probabilities have been reconstructed over repeated trials.

In the [crossed preparations](crossed_beams.json) at equal delay and \(x=\pm2h\), the fifth probability is .02668690 and \(m=1/2\) for both. Held readings on 02 at 18 give .097146 and .113696. On 45 at 14 they give .074999 and .061056. A real distinction in preparation can leave both the clock and the centre unchanged. This control changes positions in the supplied chart, without changing a physical beam pressure.

## 2b · The required joint record

On the [three fixed-volume diamonds](../../openwave/row_26/area_counts.md) at speeds \(0,+.6,-.6\), let a blind survey report \(Z=\eta A\) in a common independent calibration. Denote its conditional means on empty and click by \(z_0,z_1\). For the signed drive variation,
\[
 \delta\langle Z\rangle=-(z_0-z_1)\delta q+
 (1-q)\delta z_0+q\delta z_1 .
\]
If the final two terms sum to zero, the area and field slopes required by fixed-volume stationarity imply \(z_0-z_1=G=3.38107355\) nats. The script checks the ratio independently for each speed. This is a target for this counter. The six light cones use a different comparison.

Independent preparations give \(z_0=z_1\) for any neutral reading. More generally, keeping the neutral marginal fixed as the field changes leaves every neutral-only mean fixed. Even a blank correlation then requires conditional drift cancelling the first term. This rules out transferring the source by an unchanged external clock alone.

### How much could a hidden correlation buy?

Allow any joint preparation of the classical bit and neutral modes preserving their blank marginals. Use the blank \(X=(1/2,0)\) with no coherences to the uniform mode. Its smallest eigenvalue is \(1/4>q\). Thus every conditional preparation on click is feasible in this enlarged class. If its matrix is \(S\) and the blank is \(R\), the empty preparation \((R-qS)/(1-q)\) is positive. These are indistinguishable controls on the separate records. No joint dynamics or extension of a pure vacuum is claimed.

For a binary effect \(F\) with blank probability \(p\), the conditional probability difference is \(\operatorname{tr}[F(S-R)]/(1-q)\). The extreme values occur at the spectral endpoints. At write five \(p=.02668690\) and the active eigenvalues are .04108669 and .06566092. The full minimum is zero. The resulting lower bounds on the range between the two calibrated scores are sharp when orientation is free.

| Reader | Minimum range for gap \(G\) in nats |
| --- | ---: |
| Fifth bit | 76.44351 |
| Uniform or active | 5.95862 |
| Uniform or active if the fifth bit is independent of \(C\) | 19.92494 |

For the last line let \(r=|\mathbf v|\) at write five. Independence requires its conditional rate to equal \(p\). The conditional active weight \(m_C\) therefore lies between \(p/(k+r)\) and \(p/(k-r)\). The endpoints use opposite polarizations parallel to the fifth axis. The conditional active difference is \((m_C-1/2)/(1-q)\). Both controls agree on **every separate pilot rate and the entire joint fifth-bit table**.

| Control | \(m_C\) | Active on click minus empty | 24 at write 3 given click |
| --- | ---: | ---: | ---: |
| Independent | .500000 | 0 | .046856 |
| Lower endpoint | .406435 | −.106182 | .038076 |
| Upper endpoint | .649527 | +.169691 | .060888 |

A score difference of \(\log 2\) from the logical dimensions would give at most .39331 nats even before the fifth-bit condition. These dimensions count launch modes. The [complementary recovery theorem](../../openwave/row_26/sector_area.md) would require a code with independent edge factors, and the edge entropy equals log rank only for a flat occupied spectrum. No such identification or proper-area calibration is established here.

### Smallest additional comparison in these pilots

On the same blank trials record \(C\) and the neutral answer at write 3 on 24. Dividing its conditional rate by \(k_3\) estimates \(m_C\) within \(|\mathbf v_3|/k_3=.000363\) plus the conditional rate error divided by \(k_3\). This distinguishes the two endpoints. A single independently randomized stop gives an unbiased estimate. Use 02 at 2, 24 at 3, 45 at 4 or 02 at 6 with the [recorded probabilities](beam_blank.json). Multiply the pooled conditional rate by 10.65607321. With exact pilots and mixing weights the error is at most this multiplier times the rate error.

The four settings are minimal for exact linear recovery from the 20 deposited field-zero rows. Every triple of directional parts has full rank in the numerical table, with minimum singular value above \(3.4\,10^{-7}\). The only four rows through write five need signed coefficients. A positive mixture is available by write six. This numerical statement concerns these pilots only. Randomization must leave the conditional ensemble fixed.

This comparison tests the missing correlation. A gravity inference still needs the same events, a compatible area survey at fixed proper volume and a bound on conditional drift under both signed variations. Varying the neutral gain by hand would supply the response.

Run from the repository root with the project interpreter.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
python -B -m "$m.beam_blank" | cmp - "$k/beam_blank.json"
python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$k/test_beam_blank.py"
~~~
