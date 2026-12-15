# Predicting the first colour reports from one shared equality

**When the steady determinant weight changes from 1/17 to 1/9, two receivers change from below-chance to above-chance answers.** Their rates have independently predicted slopes. Between those preparations either receiver can lose the entire first signal while the other still sees it. The contact times stay fixed.

[Rates through six writes](steady_light.json) · [Calculation](steady_light.py) · [Full channel checks](test_steady_light.py) · [Two-half entropy calculation](../row_26/three_balance.md) · [Reciprocity test on different launches](triangle_light.md)

## 2a · One sender, two receivers

Use the [six occupied Level 4 holders](../row_26/six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number 288–291–290–481–483–480 from 0 through 5. Use the same exterior and parked lowers. On matched copies count continuing writes including waits. Start with A on 12 and 34, then B on 01,23,45, alternating. These are simulated follow-ups using supplied singlet preparations.

On unprobed copies let 290 and 481 compare their colours in the same basis at release. On the [simultaneously steady singlet family](../row_26/three_balance.md) the equality probability is the determinant weight p of each half. That family and the preparation with the branch choice recorded are the only inputs needed. In particular p=1/15 or 1/13 is obtained by pooling the same two steady preparations with respective fractions 3/20 or 9/26 of the 1/9 arm.

On fresh copies 481 replaces its letter at release by the [existing tag or independent blank](triangle_light.md). Test the sent ray at 291 after three writes or at 288 after four. Use separate copies and include all outcomes. The first A visit pairs 481 with **483**, away from both receivers. The leftward route uses B23 then A12 and, for 288, B01. Keep every appointment. Write C for 3/2 times the difference between tag and blank pass probabilities. The blank passes with probability 1/3.

| Source | 291 at three, C₃₁ | 288 at four, C₃₀ |
|---|---:|---:|
| Steady 1/17 | −3/272 | −1/544 |
| Steady 1/9 | 1/48 | 1/96 |
| Marked, same central equality as 1/17 | 3/68 | 1/32 |

## The prediction before reading either receiver

Use P for the rank-five singlet projector and Z for the ray defined by the coherent difference of determinants in [the preparation](../row_26/three_balance.md#1--why-the-same-preparation-works-at-every-visit). The launch is Z+p(P−5Z). For each of P/5 and Z the calculation traces out the old sender and inserts one basis letter. At each contact it adds i times the exchanged column to the original and doubles the squared normalization. The common electric phase drops out. Summing squared entries with the receiver matching the tag gives the pass probability without any fitted propagation factor.

For Z the two contrasts are −3/64 and −1/64. For P/5 they are 3/40 and 1/32. Linearity gives

    C₃₁ = 3(13p−1)/64,         C₃₀ = (15p−1)/64.

At p=1/17 the logical entropy of either half varies by dS = ln(8) dp. Hence the first variations are **39 dS/(64 ln 8)** and **15 dS/(64 ln 8)**. For a finite change use the measured change of p directly. The same rates follow from the change of the conserved score divided by three, even though the sweep action is unchanged. Neither slope is determined by the vanishing derivative of the full half entropy.

Using only 291's contrast, the held comparison at 288 must satisfy

    5 C₃₁ − 13 C₃₀ = −1/32.

The marked control misses by −21/136. It preserves the release equality on 23 but leaves the steady family. Thus an unverified reading of one equality is insufficient. With absolute errors ε per tag, blank and central equality, the error in comparing either predicted and measured contrast is at most (3+39/64)ε. At ε=.0004 all four steady signs are resolved. This is a required precision.

## When the first report disappears

The singlet preparation and every turn respect simultaneous colour rotations. The channel from the independent replacement to the receiver therefore commutes with all such rotations. It fixes I/3 and acts by one scalar on the traceless matrices, since that representation is irreducible. On any inserted colour matrix X the output is

    C X + (1−C) tr(X) I/3.

The pass contrast is exactly this scalar. The [test](test_steady_light.py) propagates all nine matrix units and checks every one of the twelve tag rays through six writes.

* At p=1/13 the first nonzero response at 291 is **write four**, C=−1/416. At write three the channel is completely independent of the replacement. At 288 the ordinary fourth-write signal remains, C=1/416.
* At p=1/15 the first response at 288 is **write six**, C=−179/40960. Its fourth-write coefficient vanishes and 288 waits on five. At 291 the third-write signal remains, C=−1/160.

The exact zeros use the prepared weights and the finite calculation. A weight error δ restores at most 39|δ|/64 or 15|δ|/64 respectively at the cancelled appointment. Finite counts alone cannot certify an exact zero.

## 2b · What the timing means

These are changes of the first distinguishable **single-receiver** report under independent replacement. The transmitter's other operations and joint histories at several receivers could carry more information. No elapsed proper time, new causal link, optical range or bent bearing follows. A proposed common geometry must distinguish this cancellation from a change in flight time before using the colour reports as light signals.

## Three mirror diameters

Test the [fixed-volume proposal](../row_26/curvature_sign.md) in which the three mirror pairs would span equal diameters in a flat rest reference. On separate copies use the same tag and blank in **both directions** of each pair. Launch just before the first inward contact. For a B start one can let A pass without probing before the new clock origin, since each steady preparation is unchanged by A. The marked control need not be. Earlier stops use fresh copies. The same channel calculation gives

| Holders | Visits through first response | C in either direction |
|---|---|---:|
| 290 and 481 | B | 1/2 |
| 291 and 483 | ABA | (17+3p)/64 |
| 288 and 480 | BABAB | (495−75p)/2048 |

Every earlier contrast is zero by locality. All three first contrasts exceed .23 on both steady preparations. For example, absolute errors below .03 per tag and blank pass distinguish the first reports from earlier ones by a contrast threshold of .115.

Suppose direct flights along the proposed diameters take a common time, with common additional latency. Let their sum be L. Assume launch at a bin boundary, reception on the first eligible clock bin, a common tick duration T and fixed offsets δᵢ shared between the two directions. A first response at n requires

    (n−1)T + δⱼ−δᵢ < L ≤ nT + δⱼ−δᵢ.

The reverse comparison cancels the offsets on averaging. The required intervals for L/T are (0,1], (2,3] and (4,5]. Comparing A and B starts requires stable calibration and the same timing rule across both appointments. **The two B starts alone already conflict**, even allowing an independent A latency. With equal flight times the outermost pair would require over three extra ticks of mean delay relative to the central pair.

### Does reversing the ruler help?

Launch 0→3 and 3→0 on B. Both first respond after BAB. The signed contrasts are (17+3p)/64 and (7+9p)/32 respectively. Their ratio is 73/64 at 1/17 and 13/12 at 1/9. With the preceding common speed and timing assumptions this ordinary pair lies between the two B-start mirrors 23 and 05 in flight time. Both mirrors have the same higher [odd frequency](../row_26/mirror_ranges.md). An increasing ruler fails on 23 and a decreasing one fails on 05.

Even without matching clock rates, compare ordinary pairs only, all starting B. At 291 the first responses from 288 and 480 take **one and four writes**. At 483 they take **four and one**. The one-write contrasts are 1/2, the four-write contrasts (291−207p)/1024. All four pairs have identical odd readings. Equal direct flight times would preserve the order of the senders at both receivers, even with unknown sender epochs and additive sender and receiver delays. This requires the same launch epoch per sender across targets and a reproducible monotone clock and readout at each receiver across launches. It does not require synchronization.

The guide passes tags along scheduled contacts. Route-dependent forwarding delays or an independent propagation instrument can evade these comparisons. The timing data alone give no proper area.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.steady_light"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_steady_light"
~~~
