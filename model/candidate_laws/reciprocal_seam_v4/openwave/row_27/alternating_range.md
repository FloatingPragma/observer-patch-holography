# What does the three-link arrival tell the clocks?

**At one unit of causal travel per count, the arrivals between 291 and 483 exclude an alternating clock rate that passes the five-link end test.** This checks a proposed time and distance calibration on one guide.

[Directed checks](test_alternating_range.py) · [Measured three-link arrival](outside_pulse.md) · [Adjacent and end tests](../row_26/steady_front.md) · [Action calibration](../row_26/steady_strain.md)

## 2a · Four comparisons of local records

Use the same occupied Level 4 guide 288–291–290–481–483–480, indexed 0…5, on the [ordered reference](../row_26/ordered_reference.md) and [three stationary comparisons](../row_26/outside_history.json). These are calculated follow-ups on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Each observer counts continuing writes including waits, starting immediately before A. Use fresh copies for each direction, phase choice and stop. A serves 12 and 34, B serves 01, 23 and 45.

| Pair | Launch count k | Further records n | Comparison |
|---|---:|---:|---|
| 12, 34 | 0 | 1 | First active visit |
| 23 | 1 | 1 | First active visit |
| 14 | 0 | 3 | Through A,B,A |
| 05 control | 1 | 5 | Through B,A,B,A,B |

Each direction gives a nonzero terminal pass difference for opposite phase choices. The [single-link and endpoint tests](../row_26/steady_front.md) use ±π/2 and a common random ray. The [14 rates](outside_pulse.json) use ±π/6 on the aligned first colour. In both directions the signed difference is zero after one or two visits and below −.025 after three. Errors of .005 per pass probability separate these stops. The timing argument requires both protocols to address the same appointments, with independently chosen signs.

## 2b · Compare affine clock assignments

Take light speed one. Assume that each signal between holders n links apart requires at least nD elapsed time on a static longitudinal ruler. Assume no shorter path, a common registration across copies, and that the choice first acts at launch. Allow each launch or terminal event an error at most ηT relative to the proposed reading

    time assigned to record k at i = δᵢ + k [T + (−1)ⁱ t],      |t| < T.

Offsets δᵢ are arbitrary and fixed. The alternating term tests the [ambiguity of adjacent mean durations](steady_frame.md). This is a proposed comparison of observers' dials. No external clock is used by the experiment.

For odd n, arrival i→j at k+n gives

    δⱼ−δᵢ + (−1)ʲ (2k+n)t ≥ −n(T−D) − 2ηT.

Reversing i and j negates the left side. Sum the inequalities for 1→4, 4→3, 3→2, 2→1 and separately the reverse directions. The offsets cancel, leaving

    4|t| ≤ 6(T−D) + 8ηT.

The [uniform stress interpretation](../row_26/steady_strain.md#2b--what-physical-calibration-would-have-to-preserve) requires D=T under its own hypotheses. **Testing that ratio** gives |t|≤2ηT. Exact timing then sets t=0 and all adjacent offsets equal. With a shorter ruler the same argument allows slack. Nothing here forces D=T from the arrivals.

### Why the end test alone misses it

Set D=T, η=0, t=T/10 and take offsets t times (0,3,2,5,4,7). Every first adjacent appointment passes exactly in both directions. So does 05, since δ₅−δ₀=7t at k=1. But 4→1 would have only 3T−4t to travel 3T. The measured arrival rules this assignment out.

This counterexample concerns the listed arrival inequalities at the stated ages. If an adjacent bidirectional comparison also repeats K sweeps later with the same registration, subtraction gives |t|≤(T−D+2ηT)/(2K). Extending the clock correspondence across that interval is an additional assumption.

From an A launch, 01 and 10 take two records and 04 takes five. The first required B contact is one count later. The sender at 1 can already interact with 2 during A. Only the route waits. The test measures how soon a local choice matters, without identifying a colour response with light or measuring transverse geometry.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_alternating_range"
~~~
