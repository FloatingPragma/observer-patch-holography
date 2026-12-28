# How well can one observer recover another's source record?

At observer 0's 130th query entry on bounded Level 202 opening 1501, its unmarked notebook answers one binary question correctly at best **three times in four**, for equal exposure to the four source settings. The question is whether the ordinary grant at 4 moved to its known alternative at 13. Observer 4 independently establishes the answer by counting its own issues and receipts until its first paid question. An explicit reply eliminates the uncertainty. This realizes the finite erasure example in the OPH screening theorem for a particular pair of observers and a particular recorded variable. [Source and paid cutoff](../README.md) · [Screening theorem and its physical identification premise](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SparseRecordDefectWitness.lean)

### The measured recovery error

Use the same 32-unit query on each preparation. Inspect 0's first 130 new issues and receipts, retaining their doors and order. At equal exposure, group identical local words and count the smaller of the two target populations in each group. That fraction of all arms is the least achievable **average** probability of error for this target and record. Choosing the majority bit attains it. The randomized minimax error over individual placements on 1501 is ½. In the common word for 8 and 12 the opposite target bits give error probabilities \(g\) and \(1-g\) for a guess of one with probability \(g\). A fair guess attains the lowest possible worst error.

| Opening | Indistinguishable placements in the unmarked words at entry 130 | Least error for the move at 4 | First entry at which the marked book determines the bit | By which entry has 4's own answer reached 0 on every arm? |
|---|---|---:|---:|---:|
| 1499 | {0}, {4,12}, {8} | 0 | 14 | 113 |
| 1500 | {0,4}, {8,12} | ½ | 119 | 119 |
| 1501 | {0}, {4}, {8,12} | ¼ | 87 | 107 |

An early determination uses the response table for that opening. The paid answer can be decoded with the same symbols on all three openings. On every 1501 placement, erasing the instrument bits from the enabled runs reproduces the complete question-muted sequence of paying and receiving doors at every home. The stop counts entries relative to the query start. For example, query entry 160 falls at absolute entry/credit 3992/1978 on 1500 placements 0 and 4, and 3998/1981 on placements 8 and 12. The error calculation uses only the selected word. [Partitions, local dates by placement and control comparisons](readings.json) · [Independent reader](read.py)

On 1501, write X for the move at 4 and Y for the move at 6. When Y=0, the central word reveals X. When Y=1, the two X values have identical words. At equal exposure X and Y are independent fair bits. The three possible words therefore realize the theorem's joint law with carrying probability ½. Each revealed bit value has weight ¼, and each target value paired with erasure also has weight ¼. This observation establishes that joint law and its optimal error for this record. Applying the stress bound of the theorem to a physical collar requires identifying that collar's defect with the measured error. [Checked finite implications](ExposureBound.lean)

### A test of using the missing information as a gravitational source

Keep the same native histories. Assign placements 0, 4, 8 and 12 probabilities \(t/2,(1-t)/2,(1-t)/2,t/2\) respectively. Both source moves remain individually fair and each arm still contains four grants. Their association changes. These are specified experimental weights. A natural astronomical exposure would require its own evidence.

On 1501 the ambiguous pair retains probability ½. Inside that pair the chance that X=1 is \(t\). The fair-erasure joint law occurs at \(t=1/2\). At other exposures an erasure changes the odds of X. The optimal average error for the specified exposure is \(\eta=\min(t,1-t)/2\). The conditional Shannon entropy in nats is \(H(X\mid R)=h(t)/2\), with \(h(t)=-t\ln t-(1-t)\ln(1-t)\). At \(t=1/2\) their ratio is \(2\ln2\). At \(t=1/256\) it already exceeds 6.54. Exposure bias alone changes the errors while the underlying paid books remain the same.

At a strictly positive reference \(0<t<1/2\), vary the exposure by \(t(\lambda)=t(1+\lambda)\) for small positive or negative \(\lambda\). Each setting's probability \(p_m\) satisfies \(|p'_m(0)|/p_m(0)\leq 1\). The unresolved entropy slope divided by the measured average error is exactly

\[
 \frac{dH(X\mid R)/d\lambda}{\eta}=\ln\frac{1-t}{t}.
\]

The conditional modular score computed with this reference's own posterior probabilities has the same first derivative. Any finite proposed gain \(C\ge0\) is exceeded at \(t=1/(1+e^{C+1})\). Thus a uniform bound \(|j_0|\le C\eta\) **does not follow from guessing error alone** if one identifies \(j_0\) with this entropy slope on all the allowed exposures. The dark-matter proposition assumes this gain bound for an identified physical remainder and derives a stress bound from it. For reference exposures restricted to \(t\in[\delta,1/2]\), \(0<\delta<1/2\), the sharp gain for this family of fractional variations is \(\ln[(1-\delta)/\delta]\). [Source-bound premise in the paper](../../../../../../../cosmology/oph_dark_matter_paper.tex#L751)

### What recovery error *does* bound

For a binary source and a specified range of exposure rates there is a screening bound with no fitted gain. Keep the target and detector fixed and use a differentiable exposure on a fixed finite support. If every positive preparation probability satisfies \(|p'_m|\le Lp_m\), then

\[
 \left|\frac{d H(X\mid R)}{d\lambda}\right|\le L H(X\mid R)\le L h(\eta).
\]

Here \(\eta\) is the best **average** guessing error for this target and \(h\) is binary entropy in nats. To see the first inequality, give each preparation its reference log loss \(s_m=-\ln P(X_m\mid R_m)\). Differentiating the joint entropy minus the reading entropy gives \(H'=\sum_m p'_m s_m\). The terms from differentiating the logarithms cancel by normalization in each reading class. The losses are nonnegative and their average is \(H\). For the second inequality, let \(e_r\) be the minority probability at reading \(r\). The class entropy is \(h(e_r)\). Concavity bounds the average of those entropies by the entropy at the average minority probability, which is \(\eta\). Hence this entropy response tends to zero as \(\eta\) tends to zero at bounded \(L\), even though a linear bound with constant gain can fail. [Finite sum and concavity proofs](ScreeningBound.lean)

The actual local books give a sharper answer. With only the rate budget and normalization imposed, the largest possible absolute slope is \(L\sum_m p_m |s_m-c|\), where \(c\) is any weighted median of the losses. Subtracting \(c\) leaves the slope unchanged since \(\sum_m p'_m=0\). Choose rates of opposite sign above and below the median, at their allowed magnitudes, and use the mass at the median to balance them. This attains the bound. This maximization allows the individual source marginals to vary with the exposure. The earlier paired variation keeps them fixed.

At \(t=1/256\) and \(L=1\), the unmarked 1501 words give \(\eta=1/512\), a worst slope of **0.01277973** nats per parameter unit and a bound of **0.01413544** from the error alone. At equal exposure on 1500 the bit is entirely unresolved, yet *every* normalized first-order exposure change gives zero slope because every loss equals \(\ln 2\). The [independent enumeration](entropy_budget.py) evaluates every vertex of the allowed rate set at three reference exposures, on each opening and with both readers. Run it with `python3 -I -S -B entropy_budget.py`. Interpreting any of these bounds as gravitational screening still requires identifying the physical remainder with the specified entropy variation and calibrating its parameter.

### What a boundary-area measurement could distinguish

Suppose independent rulers identify the same region along an admissible two-sided path at fixed proper spatial volume. To invoke the finite ceiling theorem, establish local saturation at the reference and the bound on that path, or independently establish stationarity for the tested tangent. Assume that the unresolved bit supplies the varying entropy term, other entropy contributions have zero first variation, and the area term is the mean of independently measured placement areas at a common positive normalization \(g\). Put \(D=A_0+A_{12}-A_4-A_8\), so \(d\langle A\rangle/dt=D/2\). At entry 130 the unresolved entropies on 1499, 1500 and 1501 are respectively \(0,h(t),h(t)/2\). Stationarity at \(t=1/4\) requires \(gD=0,-2\ln3,-\ln3\) on those openings. Each opening needs its own area measurement. Complete delivery makes the conditional term zero on every one. [Fixed-volume theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)

**Two algebras of the same 1501 record.** At query entry 130, keep the paid labels in 0's word or erase them. The marked word determines X on every arm. At \(t=1/4\) its conditional entropy slope in **t** is zero, while the erased word gives \((\ln 3)/2\). If both descriptions use the same admissible fixed-volume path, the same physical region, normalized area slope and other entropy contributions, write their common contribution to the stationarity residual as \(B\). The two residuals are \(B\) and \(B+(\ln 3)/2\). Their separation forces

\[
\max\{ |B|,\, |B+(\ln 3)/2| \} \ge (\ln 3)/4 .
\]

The bound is sharp at \(B=-(\ln 3)/4\). It rules out simultaneously using these two unresolved entropies with one such area response. The mechanical agreement alone identifies neither the physical entropy nor the area. For derivatives in the fractional parameter \(\lambda\) above, the slopes and residual bound carry an additional factor of \(t=1/4\).

The four-ordinary-grant menu fixes the number of grants and their individual location frequencies. It does not establish a matched proper volume, a normalized bright stress, or that the unresolved **ordinary** coordinate supplies anomalous stress. In particular, a nonzero guessing error is compatible with zero extra attraction. These are discriminating area targets, with no claim of measuring a halo profile.

Run `python3 -I -S -B read.py` in this directory. From the repository's Lean directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/source_telemetry/recovery_bound/ExposureBound.lean`.
