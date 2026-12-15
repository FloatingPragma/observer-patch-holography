# Can a pair history give a saturated regional bound?

**A specified comparison of two letters does, locally in the mean score.** On both central triples, one fixed rule for combining simultaneous and delayed matches gives a stationary sum with the interior entropy, for every input direction at the prepared reference. There is a strict finite upper bound near that reference. It fails on an alternating triple. The same rule applied to information conditional on the timing also fails. The comparison supplies a measurable candidate for the boundary term. Its identification with proper area at restored volume remains open.

[Calculations and controls](test_match_bound.py) · [Same-copy protocol](../row_27/history_bearing.md) · [Reference](survey_kernel.md) · [Four-stop challenge](past_price.md) · [Other coincidence test](area_parity.md)

## 2a · Two questions asked on separate copies

Use the same Level 4 follow-up on 288–291–290–481–483–480, numbered 0…5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep equal charges and the exterior fixed. A serves 12,34 and B serves 01,23,45. Count continuing records including waits. At either 290 or 481 choose one common basis uniformly from the four settings. For the active link record a match of the two letters immediately. For the other link read its outer holder now and the centre after the next ordinary visit on that same copy. Keep both outcomes of each match test and identify the times.

Let c be the first match rate, v the second. Denote the active odd rate by p and the ordered score by q. The two detectors on either triple obey

    c = (1−p)/2,       v = 1/2 − (q−p)/4,
    r = (c+2v)/3 = (3−q)/6.

The delayed test works because the centre's later letter, pulled back through its turn, commutes with the earlier remote report. The tests sum the projector products over the four bases on all 27 colour words. The ratio 1 to 2 is forced among normalized linear pools independent of p at fixed q. The two operators p and q are independent modulo constants.

Keep c and v available for controls. Use the pooled match rate to measure the gain in distinguishing matching letters from two independent uniform letters,

    F(r) = r log(3r) + (1−r) log(3(1−r)/2).

This is relative entropy in nats for a binary comparison. If the recorded pair is also symmetrized by a common random relabelling, the pooled joint table has each equal pair at r/3 and each unequal pair at (1−r)/6. F then equals the mutual information of that table. This is a statistic one can compute even when the times are known. It differs from averaging the two separate information readings.

## 1 · A finite maximum on the same instrument

Let P be the independently measured 27-label distribution, Y its Gibbs reference with per-label weights proportional to exp(−βqᵢ). The reference values from the [two-height assignment](survey_kernel.md) are

    β ≈ 1.208833245,     m = E_Y qᵢ ≈ .247884927,     V = Var_Y qᵢ < .242,
    r₀ = (3−m)/6,        k = 6β/log(2r₀/(1−r₀)) ≈ 13.749425234.

Use the exact expression for k. This is the unique gain that cancels the entropy slope for all normalized variations at this reference. It is fixed by the chosen reference and score identification, without observing the perturbation. It is not an independent calibration of a geometric area coefficient.

Write S for the label entropy and δ=q−m. By subtracting the linear terms,

    ΔS + k ΔF = −D(P ∥ Y) + k D(Ber(r) ∥ Ber(r₀)).

In particular **ΔS + k ΔF ≤ −.20 δ² for every P with q≤1/2**, with equality only at Y. To prove this let X=qᵢ−m, so |X|≤3. For |u|<1 the power series with j!≥2·3^(j−2) for j≥2 gives log E_Y exp(uX) ≤ Vu²/(2(1−|u|)). Comparing P with the normalized tilt of Y yields D(P ∥ Y) ≥ uδ−log E_Y exp(uX). Choose u=δ/(V+|δ|), giving

    D(P ∥ Y) ≥ δ² / (2(V+|δ|)) ≥ δ² / .990.

Here |δ|<.253. On 5/12≤r≤1/2 the second derivative of F is at most 144/35. The binary term with k therefore costs at most 2k δ²/35. The difference in coefficients exceeds .224. At δ=0 the binary term vanishes exactly.

**Checks that can fail.**

* On [the two opposing launches](past_price.md) the pooled match probability changes by ±1/59400 from the reference. At |t|=1/400 the changes of S+kF at each centre lie between −5.141×10⁻⁸ and −5.133×10⁻⁸ nats. Each first variation cancels. Using both letters at one time erases that response. These are calculated probability differences with no claim of finite sampling resolution.
* A fully alternating triple has q=3. Its sum **exceeds** the reference by 2.158883 nats. Thus the maximum cannot be global on the triple.
* Keep the timing as a conditioning variable and try a F(c)+(1−a) F(v) for a constant a. A change of p at fixed q requires a=F′(v)/(2F′(c)+F′(v)) for stationarity. The two cuts require **.342190 and .401368** respectively. One choice cannot serve both. The physical role of the timing information matters.

## 2b · What remains for gravity

The [finite stationarity argument](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1017-L1038) uses an actual boundary at fixed proper volume. Here the change of the pooled rate is mathematically equivalent to the change of the ordered score, though measured by different experiments. Agreement with the bulk slope therefore cannot establish a geometric response by itself. At a restored volume, test a separately reconstructed boundary, its normalization on ordinary material, and the [second-radius predictions](second_radius.md). The [reciprocal signal](../row_27/history_bearing.md) changes strength without changing its first arrival. This distinction prevents interpreting an amplitude as a clock shift.

~~~sh
.venv/bin/python -B -m pytest -q --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_match_bound
~~~
