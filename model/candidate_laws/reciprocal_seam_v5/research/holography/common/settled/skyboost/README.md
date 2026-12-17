# Ten timelike directions from the same six homes

**2a · Observer comparison.** At Level 202 fork 204 a finite sequence of neutral exchanges and empty-helper questions implements each of the ten [OPH spinor settings](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) and each of ten slower settings. Each setting has an exact success operator. The observers count every miss. Six unsigned admission frequencies at AC predict three separate signed measurements at DB under an independently testable assumption about the output rotation.

**2b · What the records determine.** Each list has rank ten for measuring a symmetric tensor, including sampling uncertainty. At $r=3/4$ the slower list satisfies $\gamma r<1$ even at the upper confidence bounds. This is a result about calibrated apertures. Transforming a physical stress measurement, a shared clock or a fixed-volume region to moving observers requires an independent correspondence.

[Plan](PLAN.md) · [Words and exact arithmetic](filters.py) · [Experiment](compare.py) · [Paired release](double.py) · [Receipt](receipt.json) · [Intervals](interval.py) · [Tests](test_filters.py)

## Registration and attempts

Use [the World opening](../sky/METRIC.md) from v5 job `20261216-v5-r13952-02`, Level 202 shot 0, seed 2026120202. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. [Registration](../sky/sky.py) checks the 111-home extract, both endpoints of each enrolled edge and the six addresses in the 28 views of observer 0 and six other receivers. Add 1600534000 to D,B,A,C,H,J = 782,777,730,731,728,776. The oriented fields along this path are 0,0,0,0,1.

The archive gives D as the sharp endpoint. The experiment uses fresh matched continuations with the [incoming AC guard](../journey/README.md), $q=\Pr(AC)=1/2$. A BD trial gives a blank. On AC, route the sharp placement to the launch seat before encoding the sign. Contacts are isolated [v5 releases](../../../../../SPEC.md#release-and-detection) on a tree. A helper answers only its own occupancy question. A helper hit stops the attempt. No intervening measurement distinguishes the two signal rails. Switches, helpers, preparations, comparisons between copies and terminal reads are supplied apparatus. The recorded stop order gives no elapsed time.

## Exact filters

Write the four seats as AC H J or DB A C after the fixed [permutation](../sky/sky.py). Read a word from left to right. Digits 0,1,2 visit the corresponding successive edge. Letters h,j ask if seats 3,4 respectively are empty, numbering the seats from 1. A digit gives $T=tI+\bar t S$ with $t=(1-i)/2$ and transposition $S$, apart from the common field phase $e^{-i/108}$. Twice gives a swap, three times the inverse. Reverse a word and invert each visit to implement the adjoint between empty-helper boundaries, retaining the checks. Each terminal success block is certified by Gaussian integers and separately by exponentiating the registered generator.

* A checked visit to an empty helper attenuates one rail by $t$. A checked inverse attenuates it by $\bar t$. Together they give $1/2$. The [three-seat echoes](../echoport/README.md) 01 and 0001011 followed by empty-helper checks give $3/4$ and $7/8$ respectively. Attenuating the two rails by $(3/4,1/4)$ or $(1,1/2)$ gives $(2I+Z)/4$ or $(3I+Z)/4$.
* Split the second rail onto its helper. Attenuate that helper by $l=1$ or $1/2$ using the other helper. Mix the first rail with the split helper by the inverse visit, using swaps for adjacency. Check the helpers empty. The block is $B_l=\bigl(\begin{smallmatrix}\bar t&l/2\\0&t\end{smallmatrix}\bigr)$. Direct multiplication gives
$$
 B_1^\dagger\operatorname{diag}(1,1/2)B_1=(2I+X+Y)/4,\qquad
 B_{1/2}^\dagger\operatorname{diag}(1,7/8)B_{1/2}=(4I+X+Y)/8.
$$
* The rail visit rotates $Z$ to $Y$. The two checked attenuations $\operatorname{diag}(t,\bar t)$ rotate $X$ to $Y$ with success $1/2$. Conjugation and a swap generate all listed permutations and signs. The longest forward word takes 58 visits and 16 helper questions. Acquisition, routing and final signs are separate.

For a success block $K=(aI+b\cdot\sigma)/m$ the gain is $d=\det K=(a^2-|b|^2)/m^2$. Write $K^2=d(\gamma I+w\cdot\sigma)$. Then $(\gamma,w)=(a^2+|b|^2,2ab)/(a^2-|b|^2)$ is future unit timelike.

| Settings | OPH normal | OPH gain | Slower normal | Slower gain |
|---|---|---|---|---|
| Identity | $(1,0)$ | 1 | $(1,0)$ | 1 |
| ±X | $(5/3,\pm4e_x/3)$ | 3/64 | $(5/4,\pm3e_x/4)$ | 1/8 |
| ±Y, ±Z | same with $e_y,e_z$ | 3/16 | same with $e_y,e_z$ | 1/2 |
| XY, XZ | $(3,2(e_i+e_j))$ | 1/8 | $(9/7,4(e_i+e_j)/7)$ | 7/32 |
| YZ | same with $e_y+e_z$ | 1/32 | same with $e_y+e_z$ | 7/128 |

At fixed admission $q$ the conditional means $u$ specify three independent sign experiments. The unconditional admission of the filtered signal and its three signed differences transform together,
$$
 (q',q'u')=qd\left(H, w+u+\frac{w\cdot u}{\gamma+1}w\right),\qquad H=\gamma+w\cdot u .
$$
This follows by expanding $K(I+u\cdot\sigma)K$ in the measured axes. Removing the gain yields a Lorentz transformation. Thus the conditional map preserves the [optical likelihood distance](../sky/METRIC.md) exactly. Its incidence depends on the input. In particular the [paired clock](../skytime/README.md) with a longitudinal analyzer would satisfy
$$
 \sqrt{1-|u'|^2}=\sqrt{1-|u|^2}/H,\qquad
 q'\sqrt{1-|u'|^2}=d q\sqrt{1-|u|^2}.
$$
The conditional rate has a direction-dependent factor. The rate per initial trial has only the apparatus gain. A fixed schedule using fraction $1/(32d)$ of attempts before the launch, recording every skipped attempt, could equalize the gain to $1/32$ across the two lists. The sampled banks use the full words without this optional thinning.

## Independent checks

1. AC reads only admissions on the six signed poles X±, Y±, Z±. The X preparation itself succeeds with probability $1/2$, with no retry. The others succeed with probability one. Divide the measured unconditional frequencies by $q$ and the respective preparation efficiencies. The mean of the six results estimates $m_0=d\gamma$. The three half-differences estimate $s=dw$. Recover $d=\sqrt{m_0^2-|s|^2}$. A **positive** filter then predicts both DB sign frequencies on each axis by the displayed transformation. No held output entered this inference.
2. Transfer separate launches of a 7:1 Z or Y mixture to DB and run the word there. Over 240 held probabilities the largest absolute error from the AC point estimates is 0.000152 after rounding up. For the slower XY word and the Y mixture the exact Y-plus probability per primary is $11/64$. A sharp entrance mark gives $13/128$. A terminal swap gives $1/64$ while preserving **every** admission. The simulated frequencies are 0.17184, 0.10157 and 0.01561. Thus admissions alone leave an output rotation undetermined. Marking every input before the filter also reduces the tensor design to at most three columns.
3. On a single Y-plus launch filter at AC, route the survivor and apply $YK^tY/4$ at DB. Reversing the order without inverting the visits transposes the block because all elementary matrices are symmetric. Two checked attenuations per rail and a swap give $-Y/2$. The return block is $dI/4$ up to phase. Delivery probability per primary is $qd^2/16$ for any encoded signal. The twenty banks give 2,045 to 2,098,328 correct returns apiece and zero wrong signs. This test includes both filters' misses.

**Uncertainty and rank.** Each bank uses $2^{26}$ independent simulated trials. The 120 calibration successes, 240 held sign frequencies, 24 altered sign frequencies and 20 return successes are within 0.0004 of the exact model probabilities. The simultaneous Hoeffding failure bound is below $4\times10^{-7}$. This bound concerns the frequencies, separate from the reported held prediction errors. For each velocity $v=s/m_0$ the admission intervals imply component errors at most
$$
 e_i=\frac{c_i\epsilon+|\hat v_i|\bar c\epsilon}{\hat m_0-\bar c\epsilon},\quad
 c=(4,2,2),\quad \bar c=8/3,\quad \epsilon=1/2500 .
$$
Form the ten rows of degree-two monomials in $(1,\hat v)$. Nonzero row scalings and off-diagonal column factors preserve rank. For each entry of this design $D$ bound its perturbation by $E_{ij}=|x_i|e_j+|x_j|e_i+e_ie_j$ with time-coordinate error zero. Exact rational inversion gives $\||D^{-1}|E\|_\infty$ at most 0.421915 and 0.754961 respectively. Hence every compatible design is invertible under the stated preparation calibration. The slower set gives $\gamma\le1.323024<4/3$ throughout the intervals. These rank and patch checks use only the admission counts.

## Two incident signals

[The paired check](double.py) uses the registered 15-dimensional two-neutral generator on D B A C H J. Route the first AC launch to DB. Deliver the independently prepared [spare U](../sky/report.py) to C and prepare the second input on AC. The four sharp preparation steps for U succeed together with probability 0.9995831155. The receipt lists each first failure. Count these separately from the two-rail comparison, along with any pole preparation losses. Never multiply the primary opportunity $q$ twice.

With both signals present, apply the word on AC H J. Park the AC result on H J by full exchanges, apply the word on DB A C, then undo parking. In DB, AC order the three effects for first failure, second failure and success are
$$
 I\otimes(I-P),\qquad (I-P)\otimes P,\qquad P\otimes P,\qquad P=K^\dagger K .
$$
The retained map is $K\otimes K$ up to common phase. During each filter the parked rail is a spectator. Full exchanges only permute seats. The numerical test checks all four input columns and all three effects to $2\times10^{-12}$ for every word. Consequently a subsequent antisymmetric comparison has unconditional weight $d^2$ times its incident weight on prepared pairs, since the antisymmetric line transforms by the determinant. The factor is independent of both inputs, including correlated ones. A physical stress interpretation needs a measured source on the same region and a justification for treating these filtered comparisons as frames.

## Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyboost
.venv/bin/python -B -W error -m "$m.compare"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "${m//.//}"
~~~

In [the receipt](receipt.json), admission rows give blank, preparation miss, filter miss, success. Each held detector row gives blank, helper misses, plus, minus. For Z launches the first failure is separated by helper question. For Y launches and controls it is aggregated. The return rows give blank, first miss, second miss, correct, wrong. These counts describe simulated follow-ups, with the archive supplying registration.
