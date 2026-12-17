# One public record for balls with different centres

[Calculation](offcentre.py) · [Receipt](offcentre.json) · [Tests](test_offcentre.py) · [Concentric journal](README.md)

**2a · Observation.** H can recover the first disclosure at either bearing from one record per offer. For balls of angular radius $\pi/8$ about the two displaced settings the measured activation slopes are **+.140542 and −.140664** per unit transfer. At $\pi/6$ they are **+.189386 and −.189469**. The enclosing origin-centred comparison gives zero slope within the sampling bound. Every one of the 24 tested ball inclusions restricts exactly, including changes of centre.

**2b · Scope.** This realizes nested classical reports on a calibrated hemisphere. The choice of balls, clock calibration, disclosure comparison, controller and restriction of public information are apparatus. The [independent geometric implication](../skywalk/README.md#conditional-fixed-volume-reading) would use the same weights given its own source and ruler premises. No area reading enters the test. An independent change of proper area or agreement on physical spatial support remains to be measured.

## What H receives

Use [v5 Holographic World fork 204](../scatter/RADII.md), Level 202 job `20261216-v5-r13952-02`, seed 2026120202 shot 0. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. [Opening](../returns/sites.json) SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. The archive supplies the opening. All repeated comparisons are simulated follow-ups.

1. Give the two [54-visit programs](../scatter/radii.py) equal weight. At $t=\pm1/16$ give them active probabilities $p_+=1/2+t$, $p_-=1/2-t$ respectively. Their three reports D, B and blank have probabilities $(p_i/2,p_i/2,1-p_i)$. After the [two exposures](../scatter/ECHO.md), undo transport to distinguish the three labels. The delivered interval action and mean routing price stay fixed. Both active labels have signed means $u_\pm=\pm(1/2,1/2,0)$ and height $N=1/\sqrt2$.
2. On fresh copies measure a bearing $v$ from the three sign means normalized to unit length. Use separate [clock renewals](../scatter/REDISTRIBUTION.md) with rates $\nu_j$ to set $N^2=2(\sum_j\nu_j^2-1)$. Assign $x=(N,\sqrt{1-N^2}\,v)$ to the program, including its blank reports. The two measured heights were .707209 and .707047. A separate forecast uses signs alone for the hemisphere point and the slope of the terminal odd frequency for the signed source. Neither forecast nor held entropy calibrates the controller.
3. Set apertures with one [CX return pilot](journal.py). A remains unobserved at X and C survives $j$ checks with probability $2^{-j}$. Predetermine the fraction receiving the next check by one 20-bit rank per C launch. The target survival is $(1-\sin R)/(1+\sin R)$. Use the observed survival $s$ in the comparator. The first two measured angular radii were .392758 and .523597 radians. The same pilot calibrates every bearing.
4. For each offer make 12 independent fair DB checks with restoration. Keep one ticket $U=(j+1/2)/4096$ for **all** balls. After the original sharp read, the [TH and UT link](README.md#what-h-receives) transfers the report to H at 1600534556. A 16-bit word contains one visibility bit, the program bit, the twelve ticket bits and two bits for the label. An all-zero word means wait. Each bit uses one H stock check and one reset check. The controller stores the registration and directs transmissions. H receives the entire word at the enclosing hemisphere. A ball's public record is its prescribed restriction of that word. These are deterministic views of a common journal. Incomparable balls need not be chronological prefixes of one another. The ordering of H's writes supplies no common elapsed time.

## The comparison and inclusion proof

For a unit centre $c$ in the upper hemisphere and a ball contained there, disclose exactly when
$$
 (1+s)c\cdot x-2\sqrt s\ \ge\ (1-s)N_x U.
$$
For the calibrated radius put $\sin R=(1-s)/(1+s)$. The ticket threshold is
$$
 b_B(x)=\frac{[c\cdot x-\cos R]_+}{N_x\sin R}.
$$
H can also predict the first angular radius that reveals this word about any fixed centre. With $z=N_xU$ it is
$$
 R_* = \arctan z + \arccos\!\left(\frac{c\cdot x}{\sqrt{1+z^2}}\right).
$$
If this exceeds the largest admissible radius the word stays hidden. At the matching bearing the first-slot probabilities were .28125 by $\pi/8$, .09765625 more by $\pi/6$, and .62109375 waiting, using the calibrated tickets. The opposite program never disclosed at those apertures. The receipt retains the first-slot counts under both interventions.

**Changing centres.** Write $d$ for the distance to $x$. If $B(c,R)\subset B(c',R')$, the centre separation $a$ satisfies $R+a\le R'$ and $d'\le d+a$. An initial positive weight can only decrease with distance. Along simultaneous expansion of distance and radius,
$$
 \frac{d}{ds}\frac{\cos(d+s)-\cos(R+s)}{\sin(R+s)}
 =\frac{1-\cos(R-d)}{\sin^2(R+s)}\ge0 .
$$
Expansion at fixed distance increases the same expression since $1-\cos d\cos R\ge0$. These comparisons prove inclusion monotonicity after taking the positive part. Comparison with the north-centred hemisphere yields $b_B\le1$. Rounding by the same midpoint ticket preserves order.

Consequently the public restriction to any smaller ball is deterministic. A waiting parent stays waiting, and a disclosed parent retains the program, ticket and label needed to repeat the smaller comparison. The [test](test_offcentre.py) checks all 24,576 possible payloads plus wait against all 24 inclusions, including intermediate centres halfway to the pole. The construction works for every ball on the frozen calibration. No record of the activation intervention is needed.

## What is distinguished

For the ideal displaced centres $c_\pm=x_\pm$, the mutual dot product is zero. At either small aperture the matching gain is $\sqrt2\tan(R/2)$ and the opposite gain vanishes. For fixed calibration and accepted ticket fractions $a_+,a_-$, the derivative of disclosed active frequency is $(a_+-a_-)/2$. The public entropy derivative equals this times $\ln2$. The distribution of waiting or disclosed program and ticket is fixed. Within each disclosure the entropy is binary entropy of $p_i$ plus $p_i\ln2$. Binary entropy cancels in the symmetric difference at the two finite transfer settings.

| Centre and angular aperture | Independent odd and sign forecast in nats | Held entropy slope in nats | Activation slope |
|---|---:|---:|---:|
| Plus, $\pi/8$ | .09770 | .09708 ± .01493 | .140542 |
| Minus, $\pi/8$ | −.09732 | −.09836 ± .01493 | −.140664 |
| Plus, $\pi/6$ | .13161 | .13164 ± .01538 | .189386 |
| Minus, $\pi/6$ | −.13110 | −.13239 ± .01538 | −.189469 |
| Oblique, $3\pi/8$ | .10413 | .10336 ± .01804 | .149400 |
| North, $\pi/3$ | .00040 | −.00070 ± .01687 | −.000090 |
| North, $11\pi/24$ | .00107 | .00001 ± .02033 | .000014 |

**The null has a precise meaning.** At the north pole every ideal aperture has equal gain on the two equal-radius sources, so the signed activation and entropy derivatives vanish. At $11\pi/24$ the actual gains both equal $3368/4096$. Erasing ticket and program gives identical marginal laws under the two transfers. Retaining them gives total variation .10278, allowing H to recover both smaller comparisons. Treating the null as indistinguishability of the full journal would contradict that restriction. On finite calibration copies the heights can differ slightly. The two tested north-centred thresholds happened to agree after rounding.

**Uncertainty.** The receipt uses $M=2^{30}$ offers per program per intervention and $2^{27}$ per pilot bank. One multinomial allocation per program and intervention suffices for every restriction. The complete ticket table has a replay digest and the receipt includes counts by membership interval. Let $L=\ln(3\cdot10^6/10^{-6})$. Hoeffding gives the common activation half-width $\sqrt{L/(4M)}/(1/16)<.001309$. The independent forecast intervals propagate the sign and odd-frequency bounds at nominal aperture. The entropy bounds compare to the frozen comparator, conditioning on the realized clock and pilot calibration. For $n=2M$, bound the linear part of entropy error by $\ln(p_{\max}/p_{\min})\sqrt{L/(2n)}$. Bound the remaining relative entropy by $\sum_j e_j^2/p_j$ with $e_j=\sqrt{2p_j(1-p_j)L/n}+2L/(3n)$ on the positive support. Stratification preserves the variance upper bound by concavity. There are fewer than 1.5 million two-sided comparisons, giving a joint sampling exception below $10^{-6}$. A midpoint ticket adds at most $1/8192$ per gain on the realized apparatus.

From the repository root, run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.inclusion
.venv/bin/python -B -W error -m "$m.offcentre"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_offcentre"
```
