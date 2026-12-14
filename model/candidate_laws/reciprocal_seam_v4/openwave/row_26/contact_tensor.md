# Can a second observer read the entropy response to a moving source?

**Yes for the longitudinal stress on the five-holder release.** Two families of receiver measurements supply the opposite entropy slope, with coefficient one, on every local term. The difference between two launch phases is sixteen times larger at one directional setting than at the other. Replacing the phases by an unread location mark gives the midpoint in all three comparisons.

[Calculation](contact_tensor.py) · [Numbers](contact_tensor.json) · [Independent checks](test_contact_tensor.py) · [Exact reference checks](test_contact_kernel.py) · [Local conservation](stress_balance.md) · [Joint trial](contact_clock.md)

## 2a · Comparisons at a shared reference

Use [the same prepared Level 4 path](contact_clock.md) 291–290–481–483–480 at the A origin, with the stationary correlated reference ρ*. Use separate copies for the local test, the signal and the first replies measuring the stress. Keep the known settings when computing the entropies. Supply the four common bases and their twelve rays. All counts below include waits.

Write Pᵢ for the odd projector on link i and Tᵢ for its turn. The [regional comparison](regional.md) uses eight slots. Repeat slots contribute to more than one holder. In the local instrument ask for [the leader's colour and change bit](contact_words.md) at the specified pair, after a single isolated analyser turn where indicated. In the signal instrument leave both matchings live. For a pulse, address the right holder with −π/6 on a ray before contact, then ask the left holder for hit or miss on that ray. For a tag, replace the sender's colour by a test ray at release and ask the receiver for match, successor or predecessor at count two.

| Slots in order | Local sign effect | Independent signal |
|---|---|---|
| 1, 2 | P₁ | Pulse at 290, read 291 after A |
| 3 | T₁† P₂ T₁ | Tag 483 → 290 |
| 4, 6 | P₃ | Pulse at 483, read 481 after A |
| 5 | T₃† P₂ T₃ | Tag 291 → 481 |
| 7 | T₃† P₄ T₃ | Run A, pulse at 480, read 483 after B |
| 8 | P₄ | Tag 481 → 480 |

Let p denote the local odd rate in the selected slot. Every reference pair, after the indicated analyser, has common rotation symmetry and odd rate 1/3 by [integer traces](test_contact_kernel.py). The symmetric and antisymmetric sectors therefore give the maximally mixed pair. Each short local table has probabilities 1/9 and 2/9 per colour. On the remote copies the averaged [pulse](mechanical.md) and [tag](first_replies.md) match effects are respectively 5I/12 − P/4 and 5I/12 + P/4 before pulling them back through the indicated adjacent turn. The reference probabilities at each ray are (1/3, 2/3) and (1/2, 1/4, 1/4). Thus the conditional entropies H at the local test and R at the receiver satisfy

    δH = ln(2) δp/4,      δR = −ln(2) δp/4.

The pulse hit decreases as p increases. The tag match increases, with two equally likely kinds of miss at reference. These give identical entropy responses. For any finite change ΔH + ΔR is minus the sum of the two mean relative entropies to the corresponding reference tables. This follows by cancelling the linear terms in the exact entropy differences. Keep every outcome. Merging the two tag misses makes that entropy slope zero.

## A third instrument predicts both slopes

Use [first replies and repeats](stress_balance.md) to measure the energy E, flux F and longitudinal pressure S at each holder, with momentum transfer to the ends included. For the three spatial weight rows w of [the regional calculation](regional.py) and settings v = 0, ±3/5 the first-variation prediction is

    H′(w,v) = −R′(w,v)
             = ln(2)/2400 Σᵢ wᵢ δ[(Eᵢ − 2v Fᵢ + v² Sᵢ)/(1−v²)].

Indeed the [balance identity](stress_balance.md#a-modular-comparison-at-three-settings) expands the contraction as a nonnegative sum of exactly the signs above. Use four times those weighted multiplicities out of 2400 equally likely tickets, keeping deterministic skips. The single-slot result then proves the formula on arbitrary coherent variations. This is a conditional entropy per selected ticket. The [simultaneous trial](contact_clock.md) addresses the separate question of joint entropy on one visit.

| v | Outer H′ toward the odd mixture | Outer H′ toward minus less H′ toward plus |
|---:|---:|---:|
| 0 | .00365828 | .00375455 |
| +3/5 | .00647419 | .00093864 |
| −3/5 | .00647419 | .01501819 |

The launch contrast changes just the seventh receiver match, by 1/8. Reversing v changes its weight by a factor of sixteen. A per-setting absolute hit error ε gives at most 2 ln(2) ε error in the predicted two-launch receiver slope difference since the used ticket fractions sum to at most one. At ε = .0001 this resolves the smaller contrast, assuming the reference and settings exact. The independently measured local response has its own errors. The [receipt](contact_tensor.json) uses 10¹⁰ as unit.

**Alignment control.** On the even input proportional to the sum of equal-colour kets, all twelve bare helicities give pulse hit 1/2. The required average is 5/12. The four aligned bases supply the second moment needed here. The check separately evolves a coherent full-register input through both live matchings and reads the stress by the third instrument.

## 2b · Limits of the result

The receiver entropy passes the first-variation test for an edge term on this preparation. The [whole-register control](edge_whole.md) and the [earlier remote survey](edge_survey.md) show why a transfer to a different entropy or reference needs proof. These are longitudinal measurements on one guide. The weights and directions are supplied settings. Identifying them with proper balls and moving observers, identifying this stress with the variation of the matter action in that geometry, and measuring the area conversion on the same regions remain open under [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.contact_tensor"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_contact_tensor"
~~~
