# Can the observers use events between two pulses to survey a shell?

**Divide each local event count by the proper time between the two arrivals there.** With calibrated event density this gives proper shell volume without solving for the lapse. The same count between fixed coordinate times is exactly blind to the mass in the proposed vacuum exterior. A separate v4 test shows why detections need a control even when both arrival times are certain on successful trials.

[Readings](shell_events.json) · [Calculation](shell_events.py) · [Checks](test_shell_events.py) · [Two-width prediction](shell_readout.md)

## 2a · Two reports at one receiver

Use the same two 24-holder guides and [pilot launches](../row_28/guide_current.md) as the [compact pulse calibration](compact_current.md). Each guide has colour 1 as background, zero internal flux, fixed compensating exterior and the equal superposition of blank and one colour 2 mark with profile E or D on 10…13. Count the individual A,B visits, including waits. These are additional simulated trials. They test local timing and detection on the guides, separate from the effective scalar pulse.

After A at count 1, the leading occupied tap for the mark is h=11 on E or 13 on D. After the next A at count 3, **add** a local interchange of 1 and 3 at h, leaving 2 alone. All three have identical charge. On a separate trial series for each d=1…5, holder h+d asks for 2 at count d+1 then for 3 at d+3 on the **same copy**, keeping both hits and misses. Neither can arrive earlier. Omitting the interchange removes the second hit.

Write a for the chance of 2 at h after count 1 and b for the chance of 1 there just before insertion. The rates are

    first = a/2ᵈ,     second = b/2ᵈ,     both = a/4ᵈ.

The unique leading path advances on every turn with squared amplitude 1/2, even when exchanging with another label. Distinct inputs behind the front remain orthogonal under each successful transfer. For the first hit at d≥2 the 2 must already be at h+2 at count 3. At d=1 a first hit at count 2 also forces h free of 2 at count 3. The second insertion then succeeds with certainty. The two leading paths use disjoint contacts while both travel. The replay retains coherence within each binary answer.

| Launch | a | b | First at h+1 | Second at h+1 | Both at h+1 |
|---|---:|---:|---:|---:|---:|
| E | 1/4 | 7/8 | 1/8 | 7/16 | 1/16 |
| D | 1/8 | 27/32 | 1/16 | 27/64 | 1/32 |
| D with all signs aligned | 1/8 | 31/32 | 1/16 | 31/64 | 1/32 |

Thus 14 sees a change of 1/16 in the second rate at unchanged spacing and first rate on the two D trials. The same holder recovers b as first × second / both. Conditioning the second answer on the first removes b exactly. A product of marginal hit rates would give the wrong coverage. Each double hit brackets one strictly interior continuing record. Counting that record only on hits gives a falling rate with distance. Dividing by the joint probability restores one per trial in expectation. At the furthest D receiver the required weight is 8192. Errors below .03 per second rate distinguish the phase control at 14, while a 1% relative calibration of the smallest joint probability requires error below .00000122. These are resolution requirements.

## 2b · What markers and clocks would suffice?

Use Inner and Outer at areal radii u=1/4 and v=1/2 in the [stationary window](../row_27/pulse_window.md). Inner emits two identified outward fronts separated by .005 on its proper clock. At the reference the first leaves at chart time −.195 and the second reaches Outer before .13 since atanh(v)−atanh(u)+.005/√(1−u²)<.32. Require coverage of the shell, for example by repeating the radial comparison in matched directions. At each stationary station record the local proper separation Δτ and count distinct agreed markers between the fronts. There is no need to synchronize clock zeros.

In a static geometry with rest volume element dV, the four-volume swept at each location is Δτ dV. If markers have calibrated mean density ρ per proper four-volume, then

    E Σ 1/(ρ Δτ) = V_shell.

The sum counts each marker once. For missing records divide each weight further by the positive inclusion probability conditional on that marker. Relative calibration errors bounded by e<1 on the combined denominator cost at most e/(1−e) in the mean. Sampling fluctuations need separate control. A constant unknown ρ cancels from volume ratios if unchanged across preparations. A drift in ρ can fake the response. The [archived commits](diamond_capacity.md) have no such calibration.

**One clock with the extra vacuum hypothesis.** In the [exterior ansatz](shell_readout.md) write F=1−r²−2μ/r and lapse exp(φ)√F. The four-volume per unit chart time is 4π r² exp(φ) dr. For φ independent of radius the mean count per unit proper emission interval at Inner is exactly

    C = ρ 4π(v³−u³)/(3√F(u)).

In this restricted family C/C₀ determines μ independently of ρ. At the blank the shell prediction ημ′=E/4 would require η(log C)′=E/[4u(1−u²)], **15.14898 wide and 30.29795 narrow**. The corresponding ηV′ values are 5.43909 and 10.87817. A radius-dependent lapse can change C without changing V, as the synthetic φ=.01r control verifies. With φ=0 even a true mass shift gives zero count change at fixed chart interval. The weighted local procedure still recovers V in both controls.

These tests are conditional. The guides have supplied second marks, local counts and selected paths. Establishing proper clocks, a shared annulus, physical pulse delivery and a marker density on those same preparations remains open. In particular the larger hit probability in the aligned control supplies no evidence of gravitational response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.shell_events"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_shell_events"
~~~
