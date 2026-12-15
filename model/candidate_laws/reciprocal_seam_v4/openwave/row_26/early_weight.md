# How many guides can change a rare answer?

**A negative fractional change at Inner costs more access to the pulse than a positive change at Outer.** At a blank early fraction of order λ², a general coherent test needs angular weight of order λ at Inner. A test confined to one path of each guide pair needs weight bounded away from zero. Even matching both pulse widths can be done by filters with no light flight.

[Calculated thresholds](early_weight.json) · [Calculation](early_weight.py) · [Checks](test_early_weight.py) · [Local echo experiment](mark_echo.md)

## 2a · Fix the blank rate first

Use the [collective signed launch](mark_limit.md#the-actual-collective-launch) and one yes/no reply without a launch label. Let the sign be hidden. Select a fixed set of k independent E,D pairs with angular weights \(w_j\) of sum W. Write \(b=\|B\Omega\|^2\) for the single-pair packet norm squared, read from the [blank probabilities](signed_marks.json). Within each pair use basis vectors 0 for blank and 1 for the normalized packet **including** its −i phase. The unnormalized launch is
\[
 \bigotimes_j (|0\rangle+\sigma\sqrt{t b w_j}\,|1\rangle).
\]
Assume any apparatus acting only there, with a fixed effect Y independent of drive t and sign σ. Set \(p=P(0)=\langle 0|Y|0\rangle\) in (0,1), with 0 now the entire blank. The effect may include an independent probe, waits, comparisons and randomization. Use all trials or a [fixed scalar acceptance](mark_echo.md#2b--a-sharp-restriction-on-an-early-return-survey).

Expand the normalized sign mixture at zero. Write u and v for the single- and double-packet vectors with coefficients \(\sqrt{bw_j}\) and \(b\sqrt{w_iw_j}\) for i<j. Their squared norms are \(D=bW\) and \(B_2=b^2\sum_{i<j}w_iw_j\). Thus
\[
 P'=\langle u|Y|u\rangle-Dp+2\Re\langle v|Y|0\rangle,
 \qquad
 -Dp-2\sqrt{B_2p(1-p)}\le P'\le D(1-p)+2\sqrt{B_2p(1-p)} .
\]
Indeed \(Y^2\le Y\) bounds the component of \(Y|0\rangle\) perpendicular to the blank. Projecting onto \(\sqrt p|0\rangle-\sqrt{1-p}\,v/\|v\|\) attains the lower end. Reverse the sign and add the projector onto u for the upper end. If v vanishes, use p times the blank projector in place of the first projector.

For K equal pairs and k accessed, put
\[
 g=\sqrt{2(1-1/k)(1-p)/p}.
\]
The maximum negative magnitude of \(P'/p\) is \(b(k/K)(1+g)\), the positive maximum \(b(k/K)((1-p)/p+g)\). The smallest k reaching a specified slope is the first integer meeting its bound, if any. Mixing with a blank-rate coin attains intermediate values. For \(p\sim c\lambda^2\) and fixed nonzero targets these bounds require \(W=\Omega(\lambda)\) for a decrease and \(W=\Omega(\lambda^2)\) for an increase. They give the same orders as sufficient when the angular mesh is fine enough.

**A local restriction.** If the unused path of each touched pair stays inaccessible, its blank and packet records are orthogonal. Tracing it out kills the cross term even for nonlinear joint readouts on the remaining paths. The same conclusion holds for any effect preserving total packet count. The bounds now omit g. For one known shape, reading the colour count and using a p coin on a blank attains them by reporting no, respectively yes, whenever any packet is present. This restriction covers the D-only pilot. It does not follow from the word “local” alone.

## 2b · Required gain in the proposed geometry

The [Inner limit](gate_ratio.md) would have \(P'/p\to-6.84056428\,E/(4\eta)\), with \(\eta>0\) fixed independently in the horizon units used there. Keep the same observers, blank rate, address and gain for both pulse widths. The following lower limits on **ηW** use the negative bound without g.

| Width | b at N=10240 | Measured moment \(E_N\) | Finite target requires ηW at least | Limiting target |
|---|---:|---:|---:|---:|
| 1/80 | .14566442 | 14.198613 | 166.70 | 166.73 |
| 1/160 | .14564323 | 28.375937 | 333.19 | 333.46 |

Since W≤1, a smaller independent η excludes the count-preserving class even at full coverage. For unrestricted effects on equal pairs divide each threshold by \(1+g\) at the chosen p and k. The finite targets use the [sign-derived moments](six_marks.py) as a test of gain, with no geometric error bound at finite deadline. For the limiting b, integrate the [spectrum](mark_limit.md#a-second-reading-of-the-same-energy) as \(\int_0^\infty |\widehat h(\omega)|^2 d\omega/\omega\) with h the derivative of the primitive. Exponential damping gives the kernel \(-\tfrac12\log((x-y)^2+\epsilon^2)\) up to a constant killed by \(\int h=0\). Its integrable limit gives .14567148 at either width by scaling. The thresholds are numerical evaluations.

**Blind width control.** With both guides and clocks fixed, a detector using only which pairs are occupied has a derivative proportional to b. At the common N its narrow-to-wide slope ratio is .999855, against 1.998501 required by the energies. In the limit the ratios are one and two. Matching the sampled primitives instead (wide at N=5120, narrow at 10240) makes the count responses identical, while the narrow energy is twice the wide energy. That last control changes the sweep calibration.

## A counterfeit without launch labels

A coherent instrument can actually reach the sharp Inner bound for narrow and match wide too. Here the filters are supplied. They use both known templates, with no report of which one was launched. At the common N the normalized packet overlap is real by reflection in the pulse centre. Its square r is .50887819 by the [ordered taps](../row_28/guide_current.md). Put \(\rho=E_w b_n/(E_n b_w)\) with subscripts wide and narrow.

Project each pair onto the span of blank and narrow packet. If every projection passes, use a narrow detector of fractional slope \(-A b_n W\). If any fails, answer yes with probability
\[
 c=p[1+A(r-\rho)/(1-r)] .
\]
For wide, the failure slope is \(b_w W(1-r)\) and the passing packet has squared amplitude multiplied by r. Thus \(P'_w=(c-p)b_w W(1-r)-p A b_w W r=P'_n E_w/E_n\). With k=64 and p=.01, .0001 or .000001, c lies in [0,1] for both the sharp \(A=1+g\) and the count-preserving \(A=1\). For example at p=.0001 the sharp test needs ηW of 2.35795 and uses c=.00034674. The same coin dilution can reduce both slopes. The projection onto a template needs access to the packet shape, which resolves the count-only objection.

**One bit of feedback nearly suffices.** For k≥2 test each passing pair separately for the vector \(\sqrt q|0\rangle+\sqrt{1-q}|1\rangle\), reversing the relative sign for all remaining tests after the first hit. Accept exactly two hits. Choose the small root of \(p=\binom{k}{2}q^2(1-q)^{k-2}\). For a fixed hidden sign let \(x=\sigma\sqrt{t b_n W/k}\). The hit probabilities before and after the reversal are \((\sqrt q\pm x\sqrt{1-q})^2/(1+x^2)\). With n=k−2 misses and j before the first hit, there are n−j+1 possible histories. Their blank average of \((2j-n)^2\) is \(nk/3\). Expanding the two hits and n misses gives
\[
 A=\frac{2/q+n-n(2k-3)q/[3(1-q)]}{k}.
\]
At k=64 this achieves 92.88%, 99.29%, 99.93% of the sharp gain for the three p values. The fraction tends to one for small p at fixed k. It uses no entangling measurement **between** pairs, but requires phase-coherent measurements within each long pair and classical coordination. Nothing here times a physical return. To transfer the gate implication, observers still need the two tag arrivals and a corrected return on the same surveyed rim, a clock calibration and the other geometric premises. The filters illustrate why a binary slope alone is insufficient.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.early_weight` from the repository root.
