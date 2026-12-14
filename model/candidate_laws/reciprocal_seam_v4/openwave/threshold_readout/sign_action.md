# Three exchange signs close an action for the measured probabilities

**The records at counts 4 and 8 predict the response at 12.** Even keeping the full joint charge layout gives the wrong sign in a direct action on those probabilities. Adding the three pair signs gives the right prediction on both held nines. Changing the partners in that measurement leaves the prediction intact and improves its precision.

[Terminal scores](sign_action.json) · [Replay](sign_action.py) · [Checks](test_sign_action.py) · [Action with hidden oscillators](staggered_action.md)

## One phase at the centre, one held reading two links away

Use the [lowest stationary duration lines](../row_15/nine_meter.md) N and P. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contact map. This is a simulated follow-up. Hold the tenth member at 1557806862, park the faces, retain every electric wait and write, and keep zero exterior. The ten holders count continuing records, repeating the four visits A (6,2), B (7,1,5), C (4,0), D (3) by left seat, including waits. Start before A.

* On separate copies holder 1557804352 applies +π/2 or −π/2 phase if it has the lower stock. Leave no mark of occupancy.
* At count 4 or 8 on fresh copies, resolve the joint charge layout without naming colours. In positive rank order ask the [three commuting exchange signs](../row_13/collective.md#the-five-choices) on pairs 12,34,56. Repeat with 13,24,56 instead. These are supplied joint detectors, potentially requiring routing at readout. Ignore no outcomes.
* Withhold the lower frequency of holder 1557806848 at count 12. Measure it on separate copies without the earlier questions.

Each entry is the slope of the terminal lower frequency with respect to the initial phase. The sender applies a phase to a projector. Thus every terminal probability is a constant plus a sine and cosine of the phase. **Half the difference** between the two arms gives the exact slope at zero.

| Preparation | Charge layouts alone | First pairing | Second pairing | Held slope |
|---|---:|---:|---:|---:|
| N | −.168316 | .050099 | .050099 | .050099 |
| P | −.394834 | .010682 | .010682 | .010682 |

The calculation fixes the scoring rules from the free sweep, launch and requested receiver, without using the sender or the third reading. It then propagates actual finite pulses through all twelve visits. The settings were explored on the known model. Two stops of one response do not on their own determine its equation.

## The field variables and action

The 252 charge layouts include every joint function of charge, including all cut squares and their products. Each has five independent colour-singlet directions. In the first pairing the three signs weighted 1, 2, 4 sum to −7, −5, −3, 1 or 7, each with one direction. The second pairing conjugates this resolution by swapping positive ranks 2 and 3. Each terminal register therefore has 1,260 outcomes.

In this basis remove the launch multiplier from the sweep and rephase each ray so that the undriven pure line has positive amplitudes r. Write the resulting unitary as W = A + iB. These A and B are real matrices for the entire sweep. They preserve the space perpendicular to r and Wr = r. Use that real space throughout, with inverses restricted to it. A first-order disturbance q + ip there gives the **measured frequency change** δP = 2 diag(r) q. A phase with coefficient J on each outcome before a sweep adds j = diag(r) J projected perpendicular to r to the imaginary component. Independent controls on every joint outcome are formal sources. The observed pulse needs just the single lower test.

    q' = A q − B(p + j)
    p' = B q + A(p + j)

When B is invertible on this space, consecutive frequency changes recover the missing quadrature. Unitarity gives B + A B⁻¹ A = B⁻ᵀ and both B⁻¹ A and A B⁻¹ symmetric. Eliminate p using p' = B⁻ᵀ q − A B⁻¹ q'. With H = B⁻¹ A + A B⁻¹ the real quadratic Lagrangian per sweep is

    Lₙ = qₙᵀ H qₙ − 2 qₙᵀ B⁻¹ qₙ₊₁ − Jₙᵀ δPₙ.
    jₙ = H qₙ − B⁻¹ qₙ₊₁ − B⁻ᵀ qₙ₋₁.

There are no auxiliary multipliers. The action is local in **sweep time**. Its couplings across layouts can be dense. This is a linear response description about the supplied line, with no claim of a spatially local continuum field, a positive kinetic term or a physical energy scale.

## Why dropping the signs fails

Let K and T be the first and second pulse responses from j to q. The source gives K = −B and T = −(AB+BA). The recurrence above implies, after a single initial pulse,

    q₃ = T K⁻¹ q₂ − K K⁻ᵀ q₁.

For a charge layout a, let sₐ be the norm of its five r entries. Set Dᵢₐ = rᵢ/sₐ on that layout, zero elsewhere. The charge coordinate is Dᵀq, and a charge-only drive lifts by D. Hence use Dᵀ K D and Dᵀ T D for the charge comparison. They are independent of which sign basis was used.

The displayed forecast is necessary for **any** real quadratic action on these coordinates alone, with finite temporal range, direct conjugate sources, and agreement with the entire first two response matrices for pulses at every start. Assume retarded response and linear superposition of finite pulse trains. As in the [causal inverse argument](causal_action.md#why-a-direct-action-on-the-measured-fluxes-fails), there is no instantaneous frequency response and the first response is invertible. Independent sources can therefore generate arbitrary finite-start coordinate histories up to any given stop. The inverse equation has no future term beyond K⁻¹ qₙ₊₁. Symmetry of the Hessian forces the past coefficient K⁻ᵀ and forbids more distant terms. The second response fixes the central coefficient −K⁻¹ T K⁻¹. The third response must then obey the forecast. Its failure on the actual lower pulse excludes this direct charge model. Longer memory with hidden variables or different source filters remains possible.

For arbitrary directly conjugate pulses on the full register there is also a dimension check that permits repeated frequencies. Write R = T K⁻¹ T − K K⁻ᵀ K for the third response. The block Hankel matrix with rows (K,T) and (T,R) has rank 2,518. Its first block K is invertible and its Schur complement −K K⁻ᵀ K is invertible too. The past pulse pair must therefore span at least 2,518 real directions to predict the next two outputs in a time-independent linear realization. A regular second-order model with no additional memory needs at least 1,259 coordinates under this input assumption. The single sender experiment tests one prediction of the action. It cannot measure that rank by itself.

## Calibration and precision

The inverse and score tolerances here are separate calibration assumptions. An error bound on the original sweep alone need not give these tolerances after dividing by small amplitudes.

For each of the three comparisons the replay tests the inverse of K extended by the projector onto r (s on charge alone). The trial inverse has Frobenius norm below 23,000 and product residual below 10⁻⁸. Invertibility survives even an extra operator error .00004 in this extended matrix by the geometric series. The smallest resolved r entry exceeds .000039. These are numerical source checks. The invertibility allowance does **not** bound errors in individual score weights.

To replay the forecast let c be r times the terminal lower indicator, entry by entry. The two score rows on raw outcomes are −cᵀ K K⁻ᵀ and cᵀ T K⁻¹ divided componentwise by r. Use s instead on the charge comparison. For each row w choose the recorded scale M = ceil(max |wᵢ|). Score outcome i by (1 + wᵢ/M)/2. The receipt gives the two mean scores for each delay, plus arm first, in trillionths. Sum M times the arm difference over both delays. Compare to half the held probability difference.

With absolute error ε per mean including the supplied score calibration, the comparison costs at most [1 + 2(M₁+M₂)] ε. At ε = 10⁻⁸ this is below .000601 for every forecast and below .000021 with the second pairing on either launch. These are sufficient simulated precisions. The controls require matched preparations and timing.

## Which scale survives changing the instrument?

The undriven two-stop evolution is an invertible change of variables from q,p. Its characteristic multipliers are precisely the nontrivial relative sweep multipliers and their conjugates. The two sign choices give different coefficients but these same frequencies. The [calibrated source spectrum](staggered_action.md#how-many-real-oscillator-coordinates-are-needed) gives 2,518 distinct visible poles. Each same-cut pulse and readout can be moved from its appointment to the preceding or following sweep boundary without crossing that cut's visit, since the flux commutes with the other visits. Thus the same pole count applies here. A regular second-order realization of all these responses needs at least 1,259 real coordinates. The measured register, less normalization, attains this conditional bound.

The smallest absolute internal angles are .007262915 on N and .002094689 on P per sweep. Neither the few measured delays nor a zero of a [reduced response](hidden_cut.md) establishes that calibration independently. Every sign and charge reading preserves the charge of the held nine. The [companion control](sector_clock.md) shifts the charged transfer angle while these responses stay fixed. The result explains why internal motions can be missing from a direct charge equation. It supplies no change of coupling at an independently measured lightest charged threshold for OW-23.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.sign_action"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_sign_action"
~~~
