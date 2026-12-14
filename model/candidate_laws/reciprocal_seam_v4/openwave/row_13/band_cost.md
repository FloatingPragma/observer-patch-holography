# What would it cost to separate the mobile nine?

**In the sector with symmetric vacancy order, both low lines on each guide have a conserved mean below that of every complete split along the path.** The cut can pass through occupied neighbours. The two sides need no empty space between them. A separate terminal comparison can rule out even a perfect outside record of whether the nine were split at an earlier stop, however long they had to reassemble.

[Bound allowing every neutral order](slot_floor.md) · [Four-count measurement](split_mark.md)

| Four-count stationary duration, radians | Every mixture or superposition of the two low lines | Every preparation entirely in the split space |
|---|---:|---:|
| Neutral N | < 3.069 | > 3.545 |
| Positive P | < 3.206 | **> 3.267** |

These are **means** on the calibrated symmetric sector with every contact on. The earlier [two-line estimate](singlet_cuts.md#a-price-bound-with-the-contacts-still-on) left the second P line undecided for this cut. The third line resolves it. A split input can still give a low individual reading. A single sweep can even reverse the mean comparison.

[New P frequencies](band_cost.json) · [Calculation](band_cost.py) · [Checks](test_band_cost.py) · [Both two-line readings](singlet_cuts.json) · [Three ordered tags in motion](whole_move.md)

## Same release and detector

Use the [mobile N and P](../row_14/mobile_charge.md) on the ten holders 1557806147 to 1557806862, with the companion at 1557806145 parked on the left. The contacts are from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. At each holder use continuing records from release, including waits, across the registered A, B, C, D visits. Keep every electric write, fixed exterior and parked faces.

At any one stop let S ask for [any division into two nonempty contiguous colour singlets](singlet_cuts.md#an-extra-question-for-the-holders). Look for a weak first or last occupied member, or the two alternating colour triples on the positive ranks. This covers their entire span, including coherent choices of where to divide. It includes the loss of one colourless member. It excludes arbitrary interleaved assignments. No intermediate cut measurement is needed.

## A conserved comparison

Use the [stationary duration reader](steady_floor.md). Measure on fresh copies the pre-visit squared cuts divided by 108 and active odd frequencies times π/2. Their sum over a sweep gives the mean of D. Averaging D over starting delays in whole sweeps gives F in the long-delay limit. Equivalently the calibrated sweep lines retain their own diagonal D prices. The mean of F is unchanged by a free sweep, with the operator transported to the corresponding offset after each visit. These are angular responses to changing the duration of the contacts. Work done by a separation apparatus has yet to be identified. Omit the same constant parked price on both columns of the table, or add 1/3 to both P columns.

The price test uses the signed colour sector with uniform coherent order of the neutral uppers and vacancy. This order is preserved by the free visits. A position readout can take the resulting branch outside it. Use the split and price comparisons on separate copies. The [N calibration](steady_floor.md) and [P calibration](../row_14/mobile_charge.md#verification-of-the-finite-comparison) supply the low lines, their prices and spectral error assumptions.

For N the first price exceeds 3.005 and the third exceeds 3.852. A split input has at most .362 weight on the first two together by the adjoint of the terminal comparison. The bound is 3.852 − .362(3.852−3.005) > 3.545.

For P let Y contain the **three** lowest lines at the chosen offset, set h = 3.370 and let L be diagonal with entries h minus 3.123, 3.204 and 3.218 respectively. These are lower prices for lines 1 to 3 and all remaining prices exceed h. Thus F ≥ hI − Y L Y†. For a unit split input y,

    ⟨F⟩ ≥ h − ‖√L Y† S‖²,
    ‖√L Y† S‖² = λ_max(√L B √L),       B = Y† S Y.

Each of the four stops gives B < .103 L⁻¹. Consequently the mean exceeds 3.267. Convexity covers mixtures. Further complete sweeps only rotate the line phases. The inequality also covers preparations supplied at an unknown one of the four offsets. Driving any of the low preparations wholly into the stated split space within the sector requires increasing this conserved mean by over .476 on N or .061 on P. It does not follow that a single projection outcome needs such an increase.

**Reconstructing B.** The receipt gives nine split probabilities at each offset, in billionths. Measure each line, then equal sums with relative factors 1 and i for pairs 12, 13 and 23. Subtract half the sum of the two diagonal probabilities from each paired reading. The first difference is the real part and the negative of the second is the imaginary part of the upper entry. Assume .00002 absolute error on each probability. The maximum row sum of matrix errors is below .00014. The checks use rational leading minors of .103 L⁻¹ − B − .0002 I. They also verify the three trial indices and spectral margins with the native sweep under the [previous assembly allowance](../row_14/mobile_charge.md#verification-of-the-finite-comparison), and allow .0001 on each selected price. The numerical spectral calibration is a separate premise of the rational check.

## Can an outside memory know whether a split occurred?

The following comparison needs **no price calibration on the rival**, even if it uses other vacancy orders. At a selected terminal offset compare the full guide, including its writes, with an independently prepared reference chosen equiprobably from the first two lines of the same charge at that offset. Use the [whole-copy exchange sign](history_sign.md#what-the-observers-do). For the projector Q onto their span, let q be its weight on the test input. The even frequency is 1/2 + q/4. The supplied clean two-line release gives **.750** on every input, including mixtures.

Choose any earlier stop followed by free motion of the guide. The calibrated lines transport Q, so q at that earlier stop was identical. From the two-line readings at all four offsets, allowing .00002 error in each compressed effect,

    a Q ≤ Q S Q ≤ b Q,
    (a,b) = (.333,.362) on N,     (.303,.408) on P.

A definite earlier split therefore gives even frequency at most .5905 or .602 respectively. For an earlier definite absence of a split the bound is 1/2 + (1−a)/4, at most .67425 on either guide. These statements also cover a classical mixture of such alternatives at different times. In particular an unread, perfectly distinguishing binary record would remove the cross terms between the two alternatives and obey the latter bound. A coherent release permits *both* answers whenever checked.

For an imperfect record, ask how well any separate memory could predict S at that earlier stop on matched trials. Let G be its effect for guessing yes. Its advantage over always guessing no is the mean of (2S−I) ⊗ G. The following bound does not assume a particular marking interaction:

    2S−I ≤ (I−Q)/(1−2b),
    advantage ≤ (1−q)/(1−2b).

To see this, diagonalize Q S Q on Q. For each unit eigenvector u of eigenvalue t in [a,b], the normalized component of S u outside Q gives a second orthogonal vector. The resulting planes are mutually orthogonal by S² = S. On each, Q is diag(1,0) and S projects onto (√t,√(1−t)). The displayed matrix inequality with b replaced by t holds by zero determinant and nonnegative diagonals. On the remaining complement Q vanishes. Tensor with G and use 0 ≤ G ≤ I. Even a lower limit of .749 on the actual even frequency would restrict the advantage to below .0145 on N or .0218 on P.

A memory can carry weaker correlations without improving this biased guessing task. These comparisons concern alternatives measurable at a chosen stop and the actual disturbance of leaving a mark. They assign no unmeasured history. They assume an isolated guide after that stop, without a reset, later conditioning or exchange of information with the memory.

## A split that looks cheaper over one sweep

On P prepare a lower on the last seat. The other eight occupied members are a colour singlet. This is a complete split. To specify an illustrative low-D input reproducibly, project the first line onto this last-seat condition and normalize. Three times apply I−D/16 to the numerical column, project onto that same condition and normalize. This designs a supplied preparation offline. During the test all contacts act normally, including the end link. The example was selected after exploring short-sweep costs.

* Its first D mean is **2.980679** and the next is **3.538731**. The receipt gives the electric contribution then each active odd rate in visit order. Error .00001 per entry costs less than .00019 on the sum.
* Its even frequency against the uniform reference is **.547193** both times. The earlier-split bound applies at every later stop. Its conserved mean exceeds 3.267, even though the first D is below both low-line prices.

The detector addresses contiguous colour divisions on the ten-holder guide. It leaves open physical dissociation work, the cost of recoupling or escaping into a larger guide, an absolute rest energy and the identity of a proton or neutron. In particular the [held and mobile orderings disagree](../row_14/mobile_charge.md#which-ordering-survives-the-reference).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_band_cost"
~~~
