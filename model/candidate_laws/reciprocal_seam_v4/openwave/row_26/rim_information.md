# A free visit raises the entropy inside three holders and lowers agreement at the ends

**291 and 481 agree less often after one ordinary visit.** The measured entropy of 291,290,481 rises by .016934 nats. Every neighbouring pair keeps its full two-colour table. A separate work measurement detects a pressure change at 290. The comparisons prove a saturated information bound at a fixed sum of neighbouring readings. Whether that condition fixes a proper volume is a separate geometric question.

[Calculated rates](rim_information.json) · [Preparation and detector](rim_information.py) · [Control and bank tests](test_rim_information.py) · [Finite inequality in Lean](RimInformation.lean) · [Physical geometry test](../row_27/collision_area.md)

## 2a · Release one exterior correlation

Use 288–291–290–481–483–480 numbered 0 through 5. Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Use the [same live bridges](six_radii.md) and hold the exterior fixed. This is a follow-up with supplied preparations, instruments and matched copies. A visit is one continuing record on each clock, including waits.

Prepare the [three-colour reference](joint_regions.md) at q=1/2. In the uniform part of weight 27/73, give the complete six-holder list the extra operator t(I−3 Swap₂₄)/729, with t=±1/12 or zero. This can be done by drawing a uniform word on the other four places and sampling an even or odd basis on 290,483. Per resolved sign label replace the uniform contribution to the pair probability by (27/73−2t)/9 for even and (27/73+4t)/9 for odd. All are positive and their sum over the six even and three odd answers is 27/73. No setting is reported to the detector.

During preparation give 291,290 one isolated ordinary turn. Release before A, which serves 12 and 34. Read fresh copies at release and after A. No intervention occurs during A. All pair letters have equal charge.

* Compare any two colours in a common random basis from the four [calibrated bases](one_visit.md). If m is their match rate, p=1−2m is the probability of odd sign. The sign formula can also be tested by a joint parity measurement. Use p for the endpoint pair 13 and u for the sum of the two adjacent odd probabilities on 12 and 23.
* On the three holders resolve the 27 labels in a simultaneous eigenbasis of C=P₁₂+P₂₃+P₁₃ and P₁₃, where P denotes the odd projector. They commute because C is invariant under every permutation on the triple. Record the complete outcome entropy H in nats. At these settings the labels are equiprobable within the four classes below. The checks verify that property before using class counts. Joint analysis or tomography on matched copies is supplied.
* At the same stop use independent launches with the [live contact detector](../row_27/collision_phase.md) to read pressure. The column at_B means an ordinary B analyser on a fresh copy at the chosen stop. Its two launch settings keep the other active contacts live. After A this is the next ordinary matching. At release it is a separate B-origin control.

## What arrives

The change initially vanishes on tracing out 483. This continues to hold through the preparation turn. The two consecutive turns on 12 make a swap. A therefore takes the change on 24 to one on 14 followed by the ordinary half exchange on 34. The old 3 was independently uniform in the perturbation. Tracing out 4 sends half of the pair contrast to 13, with zero commutator contribution. On the triple the change is precisely t(I−3 Swap₁₃)/54. Every adjacent marginal on the whole guide is unchanged.

| C, endpoint sign | Multiplicity | Reference per label | Change per label |
|---|---:|---:|---:|
| 0, even | 10 | 4/73 | −t/27 |
| 3/2, even | 8 | 2/73 | −t/27 |
| 3/2, odd | 8 | 2/73 | 2t/27 |
| 3, odd | 1 | 1/73 | 2t/27 |

Thus Δp=2t/3 and Δm=−t/3 while Δu=0. To quantify what the ends alone can read, put J=D(p‖1/3) and I=D(m‖1/3), where D on two numbers is binary relative entropy. The null 1/3 is the rate for independent uniform colours in each respective test. I also equals the mutual information of the two local colour reports on these symmetric endpoint preparations. On arbitrary inputs it is the relative entropy of the match bit.

| Launch | End match after A | ΔH | ΔJ | ΔI | Pressure change at B |
|---|---:|---:|---:|---:|---:|
| +1/12 | .355784 | +.016934 | −.019505 | −.004427 | +1/36 |
| Reference | .383562 | 0 | 0 | 0 | 0 |
| −1/12 | .411339 | −.035568 | +.036914 | +.007693 | −1/36 |

At B the two independently inferred idle readings change by 0 and t/3. The incoming score changes by 2t/3 and the centred energy and pressure by t/3. The [ten-rung store](strain_bank.md) makes a held prediction possible. Its positive packet's gain slope at receiver phase +i less that at −i must change by t/18 rungs. Propagating the full local controller on 481,290,291,288 gives **±1/216**. The unused 483,480 operation commutes with the probe and its restored price. This comparison checks contact work in the stated apparatus.

**Changed law.** Keep the same colour symmetry, correlation and order but double each preparation and release angle. Two whole swaps restore 24, then the simultaneous turn on 34 moves it to 23. The triple entropy increases while both endpoint readings stay fixed. The nearest sum now changes. With zero exchange the perturbation stays outside. The terminal B probe in both controls retains its native calibration. H always denotes the named label entropy, including when the measured projectors do not diagonalize the whole preparation.

## A bound on all 27-label distributions

Let β=2 ln(2)/3, s=ln(28/17) and w=β/s=.926065. Both slopes follow from the reference frequencies **before** the change. For any joint output list, including zero probabilities, let D₃ be its relative entropy from the calibrated 27-label reference and D₂ the relative entropy of its grouped endpoint sign from p₀=17/73. The two log-weight identities are

    ΔH = β(Δu+Δp) − D₃,        ΔJ = −s Δp + D₂.

Indeed each reference log probability on the triple is a constant minus βC. For the endpoint sign the reference log ratio to the uniform-pair sign has gap −s. Forgetting labels within either sign gives D₃≥D₂ by the log-sum inequality. Since (28/17)³>4, w<1. Hence

    ΔH + w ΔJ ≤ β Δu − (1−w) D₂ ≤ β Δu.

[RimInformation.ceiling](RimInformation.lean) checks this finite implication, including the log-sum step, given the log-weight identities and normalization. The calibration, the physical interpretation and the next match-bit bound are separate arguments. At the reference equality holds. On a two-sided differentiable family keeping u fixed the derivative of H+wJ is zero. The finite slack on the positive release is .001129 nats. No calibration was fitted to that change.

**Using just the two local answers.** Set m₀=28/73, k=2β/ln(56/45)=4.226072. Then ΔH+k ΔI=βΔu−D₃+k D(m‖m₀). This gives another ceiling on 0≤p≤1/3. To see it, each binary divergence as a function of p is the integral of its second derivative between p₀ and p with weight |p−z|. The ratio of second derivatives for the match and sign is z/(1+z). Thus the divergence ratio is its mean with weight |p−z|/[z(1−z)]. For p≤p₀ this is at most 17/90. For p₀≤p≤1/3 the factor 1/[z(1−z)] is decreasing, so the mean of z is at most (2p₀+p)/3≤175/657. Concavity bounds the ratio by 175/832. Endpoints follow by continuity. Consequently

    ΔH + k ΔI ≤ β Δu − .11 D₂.

This restricted bound also saturates at the reference. It fails globally. Give the four classes respective total probabilities (5,0,68,0)/73 and spread each uniformly. This is an admissible local comparison, with u unchanged, yet ΔH+k ΔI exceeds .277 nats. J retains its full-domain bound. The two readouts need different coefficients and can disagree. They cannot both give a universal physical area by unit conversion.

**Resolution.** With absolute error 10⁻⁵ on each class probability and the uniformities verified, each of the four terms −b ln(b/rank) has derivative of magnitude below 5 throughout the three tabulated settings. Allow .0004 on an entropy difference. At the same error per pair match, allow .00004 on Δp and .00008 on Δu. In this range |dJ/dp|<1 and |dI/dm|<.4. These bounds resolve both changes and the positive release's finite slack on the sign test. They assume calibrated reference coefficients and describe required precision, without claiming a draw of this size.

## 2b · The open physical test

The relation concerns measured adjacent odds and the information in the end reports. At fixed u a rise in H forces J down. This remains true regardless of which global description reproduces the records. The [regional stationarity theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1026-L1041) concerns fixed **proper volume** and **proper area**. A survey must identify the region, compare the volume variation and test a frozen area calibration on other changes. The [stationary shared record](../row_19/pointer_stress.md) changes both neighbouring odds. Dropping β Δu there would hide an actual contribution. A [two-region control](../row_27/collision_area.md) excludes one spatial interpretation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.rim_information"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_rim_information"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RimInformation.lean)
~~~
