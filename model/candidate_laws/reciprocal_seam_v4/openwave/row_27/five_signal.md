# Reading 291 from the two ends of an occupied guide

**Two observers can determine the central exchange score with unknown detector sensitivities.** At the specified cut seven tag frequencies through count 19 suffice for any incoming triple. They also determine all five independent common-colour comparisons and both gains. Two admissible inputs of different scores give identical frequencies through 18. The clock counts here concern different stops on matched copies.

[Reconstruction](five_signal.py) · [Independent propagation](five_history.py) · [Predicted rates](five_history.json) · [Tests](test_five_signal.py) · [Periodic inputs](five_periodic.md) · [Timing alignment](five_epoch.md)

## 2a · An experiment for 152 and 153

Use the [occupied Level 2 path](../row_26/five_chart.md) 152–288–291–290–153, numbered 0…4. Release `20261203-electric-seams-v1`, seed 2026120113, level manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. Keep the specified exterior. At the cut after 34 and 23 the subsequent visits are 12,01,34,23, repeated. Count continuing records, including waits. Supply equivalent preparations, a matched start, aligned colours and the following detector choices.

On each trial replace the sending end with a uniform choice of one of the twelve rays in four bases. Replace the receiving end with an independent uniform colour. These operations erase correlations with both former end colours and preserve the interior triple marginal. No further intervention occurs before the terminal pass test for the sent ray at the other end. The endpoint instruments can share these settings in advance. For a private message use the [independent setting procedure](five_epoch.md) and normalize its joint rate by the basis probability. Keep all trials, pooled by direction and terminal count. A measurement on a single guide at every time would change later answers.

| Sender | Baseline | Stops for reconstruction | Stops reserved for prediction |
|---|---:|---|---|
| 153 | 5 | 6, 10, 14, 18 | 22, 26, 30 |
| 152 | 10 | 11, 15, 19 | 23, 27, 31 |

Earlier than first contact the ideal pass probability is 1/3, independent of the interior. Each direction may have its own fixed affine response to the ideal pass probability, with positive gain. Subtract its measured baseline. The [clock comparison](five_epoch.md) resolves a missed first opportunity on this schedule. It does not choose the interior preparation or its cut.

## 1 · What can be recovered?

Write L,R,H for the odd projectors on pairs 12,23,13. Put C=L+R+H. The [ordered exchange](../row_26/exterior_balance.md) at 291 and the fully alternating projector are

    Q = L + 2 T₁₂† R T₁₂ = C + 2i[L,R],     A = (2C²−3C)/9.

Take x to be the six means of (I,L,R,H,Q,A), so x₀=1. The ordered score lies in [0,3]. The six operators lie in the algebra of permutations of three sites. Their trace Gram determinant is 51840. Consequently they span the six permutation directions and by the common-unitary commutant theorem all the comparisons invariant under a common colour rotation on these three sites. A measurement referring to a particular colour frame can need more information.

To see why the tag means belong to this span, propagate the numerator U of the n turns, each with numerator I+i Swap and denominator 1+i. Let W be the sum of the three blocks where the sender input and receiver output carry the same index. Averaging the matching ray twice uses (I+Swap)/12. The unitarity part gives I/4. The crossed contraction gives W†W/(12·2ⁿ) on the remaining four inputs. Averaging over the fresh receiver gives the effect

    I/4 + tr_receiver(W†W)/(36·2ⁿ)

on 123. Each product permutes positions. Joining a single output wire to an input removes that wire, with a factor three for a separate closed loop. This proves the reduction for every later stop. The [exact algorithm](five_signal.py) works in Gaussian integers and rational coefficients. The [independent replay](five_history.py) applies each of the twelve filters to the actual 243-word propagation at all thirteen stops and tests the resulting effects on the complete interior space.

## A common calibration from two different instruments

Form M from the seven rows of coefficients in chronological order after subtracting 1/3 from their first column. The observations are yᵢ=gₛ(Mx)ᵢ for sender s. M has rank six. Its unique left dependency v, normalized to 1 at count 15, supplies an observable in both units. The row

    c = sum over sender 152 of vᵢ Mᵢ = −sum over sender 153 of vᵢ Mᵢ

has all coefficients positive and c₀>.087. All six operators are positive semidefinite. Therefore B=cx>.087 for every input. Take each signed sum on the actual readings to obtain bₛ=gₛB. Divide the rates yᵢ by bₛ. Remove the row for count 15 and invert the six remaining rows to obtain x/B. Its first component fixes the absolute normalization, then gₛ=bₛ/B. The gains come from the seven readings. There is no fit to the interior labels.

With absolute errors at most ε≤10⁻⁶ on each raw rate including baselines, and both gains at least 1/2, the [test](test_five_signal.py) bounds the score error by 6900ε. After division by the true gain the errors in y and b are below or equal to 4ε and 6.8ε. Rescaling the normalized equations by the true B therefore costs less than 57ε per component. The inverse row sums for normalization and Q are below 18 and 66. Propagating their quotient and Q≤3 gives the stated bound. Small gains or drift need separate calibration.

**Sharpness.** The first six rows M₆ are invertible. From the maximally mixed x form z=M₆⁻¹ D M₆ x with D selecting transmissions from 152. Replace x by (x+t z)/(1+t z₀), t=1/1024. The trace Gram inverse realizes z by a Hermitian perturbation of norm below 24. Since 24t<1/27 the new input is admissible. Change each unit gain to (1+t z₀)/(1+t Dᵢᵢ), mixing in blind clicks of probability 1/3. Both gains lie between .99 and 1. The raw rates including the baseline agree through count 18 even though Q differs by over .019. All intervening stops repeat the latest rate. At 19 the rates differ by more than .0014. This lower bound concerns this pooled, single-tag, two-direction protocol with unknown sensitivities.

## A stationary change and a control for apparent delays

On the [five-component periodic preparation](../row_26/five_reference.md) vary the mixture weights while keeping all five strictly positive. The [interval solve](five_history.py) checks weights above .005. Write p for the common adjacent rate, h for the distant pair and a for the alternating rate. Before tagging, the [active prices](../row_26/five_lapse.md) give a wall response w=Q−2p on this family. A short-lived preparation can reverse its initial sign on long averaging. Use periodic inputs when testing a persistent response.

* **Source.** Vary Q by ±1/64 about the reference at fixed p,h,a. All three pair marginals stay fixed. The first two match derivatives are −1/64 and 19/512 toward 152, and 7/256 and 97/4096 toward 153. Thus an interior change invisible to every initial pair can be read from both ends.
* **Control.** Vary a by ±1/128 with Q,p,h fixed. Both second matches still change with slope 45/1024. The wall response and all three pair marginals stay fixed.
* **Timing.** For the positive excesses y₁,y₂ of the first two matches, the centre of the two responses is t₁+4y₂/(y₁+y₂). Changing Q from the lower to the higher preparation changes this reading from 9.666671 to 9.675109 toward 152 and from 14.762896 to 14.750969 toward 153. The control also changes both centres at fixed Q. A gain-independent change of pulse shape therefore remains ambiguous as a clock delay.
* **Calibrated window.** With known gains and adjacent rates equal, the first four rates through count 14 determine p,h,Q,a. The absolute row sum for Q is below 74. The direction (279,−1287,603,−443)/603 in these coordinates, taken with either sign at scale 1/128, changes Q but leaves the rates at 6,10,11 unchanged. The slope at 14 is 168625/823296. No other informative stop precedes it. If p is independently measured, the two earliest changes already give 31ΔQ=768Δm₁₁−640Δm₆+67Δp in calibrated match units. [Uncalibrated stationary inputs](five_periodic.md) require count 18.

The [receipt](five_history.json) gives frequencies and moments in trillionths on twelve preparations. With simulated gains 3/5 and 7/8 and offsets 1/8 and 1/32, the reconstructed moments agree within 2×10⁻¹⁰ and all six later rates within 10⁻¹⁰. A .01 gain shift about the baseline at count 22 misses the prediction by over .001 on the upper source arm. This is a reproducibility check on predicted rates. No sample noise was simulated.

## 2b · Scope and replay

The comparison determines an interior score and tests a [boundary entropy balance](../row_26/five_timing.md). Relating either to a physical stress or proper boundary requires an independent identification on the same histories. Changes of contact timing, gain and effective geometry must be distinguished. No physical lapse or gravitational coupling follows here.

The [Collider cross-check](five_replay.mjs) uses its sphere module at `ad170811639bb1f369bb74827c2550d2d5bde2b7`. The [archive reader](test_five_replay.py) independently reproduces its digest for all 102,400 first receipts and the 5×5 comparison. This checks the settlement and contact data. The occupied release and terminal detectors are RER follow-ups.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.five_history"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_signal" "$p.test_five_periodic"
.venv/bin/python -B -m "$p.test_five_replay"
node model/candidate_laws/reciprocal_seam_v4/openwave/row_27/five_replay.mjs ../large-defect-collider
~~~
