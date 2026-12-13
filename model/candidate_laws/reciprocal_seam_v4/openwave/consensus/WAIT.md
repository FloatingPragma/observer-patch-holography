# Can a release clock distinguish a rest price from an exposure?

**Two signs at each of two starting sites predict how often a freely released signal returns.** This comparison detects a price paid during contact. A price carried throughout the same elapsed count on both alternatives cancels. The difference matters for interpreting [persistence](REVIEW04.md), [inertia](RECOIL.md) and the [electric coefficient](../local_energy/BRANCH.md).

[Computed readings](wait.json) · [Calculation](wait.py) · [Controls](test_wait.py) · [Cycle comparison](../../SPEC.md#what-a-complete-cycle-can-still-predict)

## A prediction without the control apparatus

Use the enrolled contacts 16–12 then 0–16. Each participant counts continuing records since release, waits included. Put a neutral upper at 0, with two vacancies and zero flux. On separate preparations start it at 16. Repeat with a charged lower. For the lower at 0 use zero internal flux and a fixed compensating exterior. Starting it at 16 instead gives +3 outward from 0 to 16 and the same exterior. All reports are calculated on new copies. Identification of a neutral upper requires an occupancy detector.

Use the supplied coherent comparison in the specification. At count two observer 0 compares an idle copy with the released alternative by real and imaginary signs on separate trials. Match the event counts and erase any record identifying the alternative. Idle means identity on the internal comparison, including its field. Allow an unknown control phase common to both starting sites within each trial family. Turn the two plus frequencies x,y at each start j into

    Zⱼ = (2x−1) + i(2y−1),      r = Z₁₆/Z₀,      s = |Z₀|².

On a new launch from 0 remove the control altogether. Ask whether 0 detects the single at count four. The prediction is |s − (1−s)r|².

| Single | arg r, radians | Predicted return | Direct release |
|---|---:|---:|---:|
| Upper | −.78539816 | .12500000 | .12500000 |
| Lower | −.96344266 | .17339401 | .17339401 |
| Upper with extra π/2 on active contacts | −2.35619449 | .62500000 | .62500000 |

The last line changes the rule as a sensitivity check. Each time the occupied site is part of the active pair add a phase exp(−iδ), with δ = π/2. This differs from adding a price to both sites on every count regardless of occupation.

## Why the prediction works

Call the increase in electric phase per extra occupied path link D. The three possible locations cost 0, D, 2D per count by the signed write, with D = 0 or 9χ. On 0–16 let f,h denote the two stay amplitudes and b the transfer amplitude including any active phase. On 16–12 the same matrix acquires exp(−iD). The two diagonal return amplitudes after one cycle are f and exp(−iD)fh. A signal that leaves either site cannot return during the cycle. Thus s = |f|² and r = exp(−iD)h.

After two cycles the return amplitude at 0 is f² + b² exp(−iD)f. The symmetric two-site unitary obeys b²/(fh) = −(1−s)/s. This gives the prediction above for s positive. For the neutral upper f = h = (1−i)exp(−iδ)/2, giving 3/8 − (cos δ − sin δ)/4.

On the charged comparison the angle lag relative to the upper, assuming a shared δ and g = π/4, is

    L = 3D/2 + arctan[D tan(w)/(2w)],       w² = g² + D²/4.

On the supplied interval 0 ≤ D ≤ .2 the lag stays below π and its derivative is at least 3/2 since tan(w)/w increases there. The lag .17804449 gives D = 1/12 and χ = 1/108. With error at most .0001 in each plus frequency, each complex error is at most √8 × .0001. All four nominal magnitudes reach at least ½, so the lag error is at most 4 arcsin(2√8 × .0001), giving an error below .00017 in χ. These are sensitivity estimates. This is one fixed-scale electric response. No intrinsic running or onset follows.

If idle instead accrues the internal field phase while suppressing exchange, r is multiplied by exp(2iD). Using the original formula without correcting the reference then predicts **.128013** for the lower while the direct return stays **.173394**. This check can catch that mismatch. Unknown launch-dependent controller phases could still imitate a shift in r.

## Does idle supply an independent rest reference?

Give the single a cost μ on each matched count, even at rest. Both alternatives of the two-count measurement acquire exp(−2iμ), so both Z values stay unchanged. The same argument applies to every fixed-inventory comparison where the two alternatives accrue the same total stock durations. Even the output of an arbitrary coherent controller is unchanged if this scalar multiplies the entire comparison. Applying it only on the release arm rotates both Z values just like a controller phase.

The [booked hand](../../../reciprocal_seam/CLOCKS.md) can register different active exposures while parked through staging. The registered release counts include waits. No rule here gives a stock a shorter elapsed rest duration when the hand is parked. A genuinely different proper time Δτ on two recombining routes could give a relative phase −μΔτ. It would require an independently calibrated duration difference, a proved phase law and a reference for the other phases. Unread records distinguishing the routes can erase interference. Even a clean difference would give μ modulo 2π/|Δτ|. In this test assigning distinct elapsed times to active and waiting contacts would only identify their phase difference together with δ.

## Replay

Level 1 release `20261203-electric-seams-v1` provides the wiring. Mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Omit `--mounted` for deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.wait --mounted
    .venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_wait.py
