# Can the echo receivers use a local modular frequency as their clock?

**The two candidate readings at one receiver disagree about the change of rate.** In one stationary preparation the larger frequency gives a relative ratio .99427 and the smaller gives 1.00373. The registered pulses arrive 4,096 counts apart in both preparations. A third preparation separates even arbitrary positive monotone homogeneous combinations of the two frequencies from the rate inferred under the timing assumptions.

[Calculation](echo_clocks.py) · [Recorded rates](echo_clocks.json) · [Checks](test_echo_clocks.py) · [Single tagged echo](triangle_echo.md)

## Same observers and the same calibrated launch

Use the Level 3 simulated follow-up on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Count one continuing record per c2 field step. Hold matter fixed. The trial supplies the horizon, the aligned appointments and access to local face differences, flux and the seams needed to centre the flux. It does not extend a sealed journal.

Observer 346 drives face 127 with independent fair signs times .1 at its counts 0 and 4096. Observer 84 records the signed raw flux response of 40 after each launch. For the return use the [three-port measurement](triangle_echo.md) with the same enabled or disabled setting across both sends. Here the supplied mirror adds the raw flux to the potential on 40 only after steps 2 and 4098. The first response arrives just before each such operation. The mirror is a timed intervention. Its appointment cannot independently establish propagation time.

Average all eight arms. At each launch take the difference of the two signs divided by .2 for the forward response. Subtract the disabled sign difference from the enabled one for the echo. Use fresh terminal copies at each requested stop. The second pulse travels in the field left by the first. For a continuing forward reading, a linear meter may copy the receiving flux to a fresh pointer at each stop, with independent zero-mean conjugate back action on the potential. This preserves the signed mean by linearity. No trial is selected by its first outcome.

Both forward contrasts vanish for one step, then equal 2/27 on the second. The returned vector on (126,127,128) is zero for three steps, then (0,4,2)/729 on the fourth. The angle is 30° in the local detector. These are statistical responses to the labelled pulses. The recurrence is linear, so the coefficient of the fresh sign is unchanged by either background or earlier drive. This explains why a replay of means suffices for these comparisons. The [sky test](echo_sky.md) checks whether this angle corresponds to a surveyed direction.

## Which clock could be calibrated?

On unprobed copies prepare the c5 reference and the [stationary additions](../row_26/smooth_cap.md). Add independent Gaussian shifts of variance one in both normalized quadratures of the slowest mode, or 1/3 each on the lowest three modes. A further test adds variance one or two in mode nine alone. This mode was selected after inspecting the first twelve. Each preparation is invariant under the free rotation. The sources extend over the chart. They are separate from the Level 1 colour experiment.

Stations 346, 84 and 87 read the triples (126,127,128), (39,40,41) and (7,40,41). Use the covariances of the [cap questions](../row_26/cap_mix.md) on separate copies. For the two canonical pairs condition on the commuting total centred flux by the Schur complement. With conditional covariance V, let ν be the two positive symplectic eigenvalues. Each conditional oscillator has population ratio (ν−½)/(ν+½). Its negative logarithm κ is a modular phase rate. The reconstruction assumes the stated Gaussian family.

A common multiplication of the modular clock at a station would preserve the ratio of the two κ values. Sort by decreasing κ to allow even a change of canonical axes. The independent test recovers κ from the position and momentum blocks separately and detects a genuine 1% change in a synthetic clock after canonical mixing. In both of the first two tests, the two nominal fractional changes at each station differ by more than .001.

Suppose the number of records per unit of a common stationary comparison time scales with κ when the preparation changes, with an unknown fixed gain at each station. Compare the 84-to-346 change relative to the reference. Using inverse rates inverts the ratios.

| Addition | From larger κ | From smaller κ |
|---|---:|---:|
| Slowest | .994273 | 1.003733 |
| Lowest three equally | .997388 | 1.001824 |

For each preparation assume a common static delay between the two equal-phase launches, each event located in its single reported bin (n−1,n] at either end, and a stable proper interval per count on each station. The [stationary lapse comparison](tag_intervals.md#what-bounds-a-clock-ratio) also needs one common proper unit per count, or independent knowledge of the local rate conversions. More directly, test the proposal that the two **effective count rates in the same static comparison** scale as the selected κ values. The ratio of such rates inferred from D=4096 counts at both ends lies between (D−1)/(D+1) and its reciprocal. Comparing two preparations squares those bounds, giving **.9990239 to 1.0009771**. All four predictions miss even with independent ±.0005 errors on each input κ. These are resolution requirements. They do not include probe-induced changes in the clocks or changing propagation delays.

## Can another combination restore agreement?

Consider any positive function of the two gaps that is nondecreasing in each and homogeneous of degree one. Each station may use its own fixed function. If each gap changes by a factor between l and u, the combined answer changes by a factor in [l,u] as well. This follows by applying monotonicity to l times the original vector and u times that vector.

With one unit in mode nine the **smallest** factor at 84 is .9992435 and the **largest** at 346 is .9970483. Every such combination gives a relative factor at least 1.00220 before errors. It exceeds 1.00175 even with the stated gap errors. Doubling the variance also excludes the interval. The reciprocal version misses below it.

This tests local modular frequencies as scalar calibrations of the observed count rates. The result allows a change of the entire local modular generator, a physical clock based on a different comparison or a separate conversion from proper ticks to the common coordinate. Neither a zero gravitational shift nor the sign of a gravitational shift follows. The field spectrum, energy and clock need independent physical identifications for OW-26 and OW-27.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.echo_clocks"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_echo_clocks"
~~~
