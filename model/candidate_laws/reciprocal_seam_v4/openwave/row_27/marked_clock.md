# Does the direction of arrival survive a clock check?

**Observer 73 sees the same two channels fire in opposite orders for senders 148 and 193.** A single arrival followed by fixed channel delays cannot explain this. Two phase references on the same trials let the observers check whether a change of timing would fit both frequencies. A change of the source leaves both readings intact. A change of the propagation rule can alter both and fail the clock check.

[Recorded comparisons](marked_clock.json) · [Calculation](marked_clock.py) · [Independent checks](test_marked_clock.py) · [Direct marks](direct_marks.md)

## What the observers measure

Repeat the near [four-station experiment](direct_marks.md#the-field-experiment) on the Level 3 sphere, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. This is a simulated follow-up. Hold matter fixed. Use one continuing record per [registered free field step](triangle_echo.md#one-clock-three-readings) and the supplied launch alignment. Use fresh copies for terminal readings through record 33.

Each of the four stations sends 14 marks. Keep their original 56 balanced sign patterns over 64 trials and add four more in unused Hadamard rows 57–60. These patterns are orthogonal. They need no statistical independence. Each receiver multiplies its raw flux by the chosen sign, averages all trials and divides by the drive amplitude .1. Repeat the entire comparison with a blank and with the two [source impulses](../row_26/flux_pair.md) on seams 123 and 171, once with equal signs and once with opposite signs. Average the hidden common sign fairly.

Observer 73 records the first signed responses above .000005 in magnitude on three incident faces. All 14 releases per sender give the following offsets from launch in the aligned records.

| Sender and face | 32 | 35 | 36 |
|---|---:|---:|---:|
| 148 on 59 | 4 | 3 | 3 |
| 193 on 71 | 2 | 3 | 3 |

Earlier responses vanish by path length. Independent shortest-path sums give every first amplitude above .0007. An absolute error of 10⁻⁷ per raw mean gives at most 10⁻⁶ per decoded reading.

Let r be a point arrival and ℓᵢ a fixed delay to channel i. For 148, the boundary of 73's third bin lies at or after r + ℓ₃₆ and strictly before r + ℓ₃₂. Thus ℓ₃₂ > ℓ₃₆. For 193, the second boundary forces ℓ₃₂ < ℓ₃₆. This contradiction survives arbitrary arrival times and any increasing clock. It excludes that point detector with fixed latencies. A directional aperture, multipath propagation or signal-dependent detection can give different orders. No angle follows from the order alone.

## A second comparison on the same releases

Prepare two distributed references using signed incidence C, area matrix A and L = CᵀC. Select modes 371 and 347 in increasing eigenvalue order with the constant at index zero. We selected them for appreciable amplitudes at all three readers. For Lv = λAv take vᵀAv = 1 and v₃₆ positive. Put θ = acos(1 − λ/18). Each reference uses two sign rows a,b and adds the following at launch in action-one units.

    p₀ = .1 Av a
    q₀ = .1 v (a/6 − 3 b sin θ / λ)

Here p is raw flux and Cq is the electric increment. Updating p by −Lq/3 and then q by A⁻¹p/3 gives

    Zᵢ(n) = mean[pᵢ(n) (a + i b)] / .1 = (Av)ᵢ exp(+i n θ).

The plus sign follows from the negative sine in the launch potential. Local amplitudes can be negative. Taking Zᵢ(n)/Zᵢ(0) cancels the local sign and any reversal of the eigenvector. The two advances are .99990045 and .98414699 radians per record. The replay retains every direct mark and both predicted rotations at 73, 148 and 193 through count 33. Linearity cancels the source displacement from each signed mean.

The same trials still resolve the source. At record 23 on face 36 the excess **mean square** above the matched blank is .435042 with equal signs and .260323 with opposite signs. The common vacuum variance cancels under displacement and the random common sign cancels cross terms. At .00001 error per excess the difference exceeds .1746. The [launch entropy](direct_marks.md#recover-the-source-on-one-of-those-clocks) pertains to the source before adding the probes.

## Control that can change both readings

Disable just the two parallel springs 98 and 180 between faces 30 and 32. Subtract their two outer products from L, keeping the original launches and calibrations. This supplied change is outside the registered evolution. The 193 offsets become 3,3,3 while 148 still gives 4,3,3. Unit bins, flights 2.25 and 2.75 respectively and delays .5,0,0 now reproduce these two rows.

At record four take the argument of Zᵢ(4) / Zᵢ(0) times exp(−4iθ) for each reference.

| Observer and face | Mode 371 residual in radians | Mode 347 residual in radians |
|---|---:|---:|
| 73 on 36 | −.104316 | −.103004 |
| 148 on 59 | 0 | 0 |
| 193 on 71 | −.034227 | −.066157 |

If only a common elapsed time changed, with fixed frequencies and no additional phase offsets, the residuals divided by their respective θ would agree. At 193 they give −.034231 and −.067223 records. Through count four each radius exceeds .1, so the two-endpoint phase error is at most 2 asin(√2 · 10⁻⁶/.1) < .000029 radians with calibration fixed. The discrepancy still exceeds .0329 records. Successive measured advances stay below 1.07 radians. This inference assumes the resolved branch with no hidden turns between samples. The frequencies come from the supplied chart. Mode mixing can change these readings.

## Scope of the shared record

Under [scope 2a](../../../../../docs/INTERPRETATION_AND_TERMS.md#what-an-experiment-tests) the observers resolve the source and compare three arrival channels and two independent phase probes of the same field. Under **2b** they can agree on that order reversal and compare phases on the common release history. The probes require distributed preparation. Neither establishes an independent material clock or a proper-time ratio. Identifying source-induced bending or dilation still needs a bearing and clock calibration on the shared geometry and a source response or a proved implication to those readings.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.marked_clock"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_marked_clock"
~~~
