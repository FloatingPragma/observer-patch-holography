# What would a missing tag have to exclude?

**On the five-holder guide, even ideal coherent measurements at every visit boundary leave the flight fraction without a positive lower bound if unobserved storage is free.** A calibrated limit on how long a direct signal could remain invisible would change the inference. On just the two end clocks, a limit of 2.85 receiving ticks implies more than .0375 light ticks per proposed link.

[Native tests and timing controls](test_port_range.py) · [All eight paths](crossed_echo.json) · [Two-clock experiment](crossed_echo.md) · [Energy calibration](../row_26/outer_mass.md)

## 2a · Two launch phases

Use the same [Level 4 release](../row_26/shared_relays.md) on 291–290–481–483–480 and the correlated reference R. Send a fresh tag or blank from an end. Compare the remote colour-match frequencies on copies without earlier reads. The test propagates the full registered turns. On this common-rotation invariant reference one agreed ray gives the same frequencies as averaging over all twelve.

* Launch from 291 at an even age, or from 480 at an odd age. Through elapsed three the other end cannot depend on the tag. At four the tag minus blank contrast is .04145689 in both directions.
* Delay either launch by one visit. The first difference moves to five, unchanged. The idle end's replacement commutes through the missed visit and the undisturbed reference repeats after two. This explains all aligned repetitions. Even the adjacent holder shows no influence through one in this setting, against 1/3 on the active setting.

These zeros follow from the order of disjoint contacts, for every local detector on the remote holder. The nonzero differences are readily distinguished at .0001 error per probability. An exact absence in that contact experiment is still different from a certificate about every available optical path.

## 2b · A sufficient optical test

Use the flat, static reference placement from [crossed echoes](crossed_echo.md). The two end stations are separated by 4L in units with c = 1. Write τ₀, τ₄ for their constant proper tick durations and τ for their mean. Allow arbitrary epochs. Grant a direct channel with the following independently verified sensitivity at **aligned starts only**. If the receiving clock allows 4L plus β of its own ticks from emission to the selected question, the incoming tag must already be distinguishable at that question. This includes any aperture delay, storage, loss and sampling effects. It requires an actual guaranteed signal in that window.

Use the two successive three-count misses in each line on identically timed copies. Arrows specify separate probes, without relying on a reply to a missing tag.

    291(0) → 480(3) → 291(6)
    480(1) → 291(4) → 480(7)

In the first line the time available across the two tests adds to 6τ₀. Their absence implies 6τ₀ < 8L + β(τ₀+τ₄). The second line replaces the left side by 6τ₄. Adding gives

    L/τ > (3−β)/4.

At β = 2.85 this is .0375. With equal synchronized clocks the threshold is sharp as a bound from these inequalities. Take flight 4L just above (3−β)τ and make up the balance to an arrival just after three with allowed storage. The positive fourth comparison remains possible. At β = 0, synchronized placements with .75 < L/τ ≤ 1 reproduce the optical reach between the aligned opening events at opposite ends, which differ by odd counts, and the positive fourth count.

**Why the missing premise matters.** One cannot extend exact agreement of optical reach and scheduled reach to every phase. At any adjacent active pair with tick durations u,v, the two opposite one-count transmissions give 2L ≤ u+v. One visit later the same edge is idle. Treating both absences as optical impossibilities would give u+v < 2L, even with arbitrary clock offsets. The [OPH causal precursor](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L383-L412) supplies forward placement. Exact order reflection needs further separation tests. Neither that result nor the [clock and region premise](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) supplies β.

## Why another boundary clock cannot settle this alone

Allow hidden coherent residence, no independent access between visit boundaries and no requirement fixing path length through the apparatus. Take aligned unit ticks and any 0 < z = L/τ ≤ 7/8. The following are alternative timing assignments to the **same** registered colour channel, not extra operations claimed for the law.

* Keep both colour signals undisturbed at their ports for (1−z−1/8)/2. Carry them to the midpoint in z/2, apply the original turn there over 1/8, then reverse the trips and port waits. Idle holders keep their colour. The two active pairs are disjoint. Nothing is copied.
* The local turn rate is fixed in both assignments, with positive generator 4π times the odd projector during the exposure. Every complete turn is the same complex operator, including its phase. Restore the common electric phase for the original exterior. An additional scalar rotation proportional to the entire elapsed interval also agrees. The test checks z = .01 and .75.

Consequently each visit gives identical joint outputs even with arbitrary reference systems. Applying the same local instruments at the next boundary gives the same branch weights and the same conditional outputs. Induction covers every finite adaptive sequence, including the [phase echoes](relay_phase.md), clocks retained alongside the colour, and arbitrary coherent analysis of returns. This is a limit of what the sampled records identify. It imposes no bound on the internal transport energy or strain response of such an apparatus. A measured response to residence, a specified continuous coupling throughout a visit or an independently surveyed light channel could distinguish these assignments. The [surrounding field survey](../row_26/word_ranges.md) does not spatially separate the five holders.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_port_range"
~~~
