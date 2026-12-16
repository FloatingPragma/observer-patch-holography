# An independent neutral wave as a speed reference

**2a · A blank on the same eight holders fixes a candidate wave speed of
1/√2 cells per sweep.** If that is the speed of light and the moving
pair's phase serves as a universal clock, the two Doppler readings fail
together. The moving clock reads about **0.844** at the matched speed.
The laboratory comparison requires **0.941**.

[Terminal probabilities](neutral_pilot.json) · [Calculation](neutral_pilot.py) ·
[Generator, waves and controls](test_neutral_pilot.py) ·
[Separate clock comparison](moving_clock.py)

## What the pilot measures

Use [entry 1235](spatial_inputs.json), Level 202 r13952, seed 2026120202,
shot 0, release 20261203-electric-seams-v1, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups on fresh copies. Keep the [two contacts](branch_ratio.md),
exterior, electric writes, lower 5 and upper 4 at both fields f = −1, 0.
Count two continuing local records per sweep, even links then odd.

On the finite eight seats keep the lower at seat 0 **at launch only**.
Prepare the neutral upper at seat 4, at 5, or on (4 ± i5)/√2 in position
notation. Seat 6 asks whether it holds the upper. The four probabilities
are zero at write one, then ¼, ¼, ½, 0 at write two. The reverse setting
uses 7,6 into 5 and gives the same list. Seats 4…7 are 1370899719,
1370899718, 1370899724 and 1370899727. All attempts count. The lower can
reach at most seat 2 and factors out in these two writes. The replay checks
the actual open ends, including the lower's possible second-write wait.

The two sharp rates are x = p₁p₂ and y = (1−p₁)p₂, so the two hop
probabilities x/(x+y), x+y each equal ½. Loss of relative phase preserves
them but gives ¼ for both coherent tests. Under a homogeneous coherent
repeat of the registered neutral turn with p = sin²g, removing the
constant sweep phase gives cos Ω = 1−p−p cos K from the two-site trace.
At K = π the limiting group speed is √p = x^(1/4). The two-write
measurement calibrates a local transfer. Inferring a long wave assumes
this continuation. A first possible signal can advance one whole cell
per sweep. The limiting group speed and this front answer different questions.

## Change the launch and hold the clock reading

For the laboratory laser frequencies divided by the two rest frequencies,
call the ratios r,t. If r = F/(1−β) and t = F/(1+β), they require
β = (r−t)/(r+t) and F = 2rt/(r+t). Use [Botermann et al., Table I
and Eqs. 1–4](https://arxiv.org/pdf/1409.7951#page=4), both line
assignments and the separate [harmonic-mean test](moving_clock.py).
After allowing five quoted widths on each frequency both require F > .941.

On the supplied 212-seat continuation choose the two opposite pitch
offsets so that **both** [charge currents](centre_current.md) equal
β√p. Use the sign of each offset as in the receipt. For the first
ordering the target is .239269 cells per sweep. Carry the [same
four-phase comparison](branch_ratio.md) between these two profiles.
Seat 4 tests for the lower at writes 0,2,4 and seat 6 at launch. Half
the spatial phase advance gives Q, minus one quarter of the phase change
over two sweeps gives W. Repeat at the resting pitch to obtain W₀.
Along a path of speed v (the mean of the two measured currents) the
inferred phase ratio is F = (W−vQ)/W₀.

| Field | Pitch offsets at first ordering | F | F after swapping laboratory lines and relaunching |
|---|---|---:|---:|
| −1 | −.00747114, +.00747212 | .844666 | .844698 |
| 0 | −.02251837, +.02260218 | .843247 | .843279 |

A square-root wave with the matching speed passes the code's dilation
control. The pilot and the pair are different launches on the same local
law. Transferring a neutral speed to a physical light signal, the supplied
phase convention, interpreting the phase along v as a carried clock, and
identifying that clock with the ion's common transition factor are all
assumptions. The calculation rejects this combination for these launches.
It establishes neither a lithium spectrum nor a failure of all clocks.

## Resolution

Fix the launch profiles and their norms. For error e = 10⁻⁵ per probability
the four-phase contrast has error at most √2 e, since each opposite pair
of squared norms sums to four. Each argument costs at most
asin(1.415 e / |contrast|). Add the two costs before dividing by two for Q
or four for W and W₀. Each current costs 2e. Substituting interval endpoints
gives F < .892 on all four trials. This bounds readings on fixed
preparations, excluding unknown errors in selecting and transferring them.
A sufficient 99% simultaneous Hoeffding budget is 51,054,861,262 independent
copies per binary question for 136 questions. This is a resolution estimate.
The receipt contains computed probabilities.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.neutral_pilot`.
