# The spherical scalar comparison from two signed pilot readings

**Both remote groups see the spherical reading at the pilot speed.** D’s two active half echoes predict +1.348736 for the spherical average and −.190834 for the symmetric line. At B and G the respective measurements are +1.348687 and −.190822. Changing only one polarization switches the comparison. A single fixed polarization on both paths distinguishes the two directions.

[Sign records](cut_carrier_signs.json) · [Reader](cut_carrier.py) · [Receipt](cut_carrier.json) · [Independent checks](test_cut_carrier.py) · [Finite identities](CutCarrier.lean)

## 2a · The same product on a selected band

The [earlier smooth comparison](cut_speed.md) gave nearly zero on these arms. Here we change the polarization and frequency selection. Keep the same two paths, blank, allowed turns, tap locations, local clock, difference on the second guide and product at equal lag. The new sign probabilities are simulated follow-ups. The [Level 202 manifest](../../openwave/slice202/receipts/level202-r13952/manifest.json) identifies associated group 4077605815 on release `20261203-electric-seams-v1`, run `level202-r13952`, seed 2026120202, SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies no polarized transmissions.

A starts at tap 1542 and D at 1674 on each supplied 3088-holder path. Use 0 to 770 sweeps at two continuing writes per sweep from release. There is no route to an end and back to a receiver within these waits. Take c=cos(π/8), s=sin(π/8). Select one of the two normalized profiles

    u₊=(c,is),       u₋=(s,−ic).

On the first guide launch the profile in equal superposition with the blank. On the second use the same procedure with profile (u,−u)/√2. Each guide takes its own polarization. Measure at a shift of d pairs by the same chosen profile. Choose a tap with probability proportional to the modulus of its coefficient. Rotate the terminal X,Y axes by the phase of that coefficient. On fresh copies the two plus probabilities p and q give the complex response

    (sum of coefficient moduli) × [(2p−1)+i(2q−1)].

The choice of phase, coherent preparation and detectors are supplied. Each direction of the lag uses a nonnegative wait. For reversed order conjugate the reverse transmission.

### Which part of the spectrum?

In the [two-turn calculation](../../openwave/row_28/guide_current.md) put v=sin²(k/2). The pair sweep is

    −iv I + (1−v) X + (sin k)(Y+Z)/2.

The two profiles diagonalize the linear term about k=π, where both eigenphases meet at ω=π/2. This is also the carrier of the [active echo](cut_flight.md). Keep the upper side of each pilot, π/2<ω<π. Read the frequency relative to π/2 by multiplying each response at n by iⁿ. This is a two-sided spectral selection on records. The choice of positive detuning is an input. It does not follow from the blank alone.

For k(ω)=2 arccos[cos(ω/2)−sin(ω/2)] and σ=±1, the two signed spectral densities before this selection are

    aσ = k′/(2π) [cos(dk) + iσ √(2 sin ω/(1+sin ω)) sin(dk)],
    bσ = 2 sin ω aσ.

Indeed the real expectation of the sweep is σ sin k/√2. Dividing by cos ω gives the difference of the branch weights at that momentum. On the reverse momentum the sign changes. Summing the two contributions yields the first expression. The difference profile adds 1−cos k.

### Why a spherical average appears

Let d/N approach r. At ω=π/2+x/N, aσ times (−1)^d tends to exp(iσ√2 r x)/(√2 π). The second density tends to twice this after the same sign. Their local product fixes the normalization 1/π², independently of travel time. At A the measured edge values .225079079 and .450158158 agree with these predictions.

Call the filtered responses Aσ(n) and Bτ(n). For a rapidly decreasing smooth test f, with Fourier sign exp(−ipt), the equal-lag reading satisfies

    π² N Σₙ Aσ(n) Bτ(n) f(n/N)
      → ∫₀^∞ f̂(p) ∫₀ᵖ exp[i√2 r (σx+τ(p−x))] dx dp.

To obtain this, convolve the two selected densities. Their sum of detunings lies in [0,π], excluding a second alias at 2π. Poisson summation gives the displayed limit by the edge expansion with x and p−x the two scaled detunings. The densities are bounded near zero and have bounded absolute integrals elsewhere. Rapid decrease controls the omitted terms.

For matched polarizations the inner integral is p exp(iσ√2 r p). With opposite polarizations it is p sinc(√2 r p). Uniform splitting of p gives a uniform projected cosine 2x/p−1. This is exactly the angular factor of the [massless scalar covariance](../../openwave/row_28/current_field.md), with the same positive frequency weight p. To express the reading as the conventional scalar two-point function with unit gain, divide by 4π². Neither an angular mesh nor a directional delay enters this detector.

The new channel has the same limiting local covariance as the original current after the stated normalization. The original low frequencies and the two upper sidebands are distinct selections of the records. Equality of local covariance does not identify their joint fluctuations or the finite modular clocks.

## 2b · Which predictions survive at the other taps?

The signs determine the reading before the reader consults distances. For each leg sum the two-sided lags with factor exp(iωn)/(2π), using unit weight through |n|=385, then the regularized beta function Iᵤ(5,5) with u=(770−|n|)/385. Integrate scaled detunings from 0 to 12 on each leg, multiplying by π² and the Fourier test of their sum. The frequency grid spacing is 1/96. Seven-point Newton–Cotes weights are positive. At N=64 take f(t)=exp(−t²/2+ict). A records 6.806149 at c=1 and .523475 at c=−1, against 6.806672 and .523487 in the limit.

For c=0 compare D’s signals at B and G, each at a measured half echo of 90.509668 sweeps. Average the two opposite assignments to obtain the spherical result and the two matched assignments for the line. Keeping both positive gives imaginary parts −1.634329 and +1.634329 respectively. The [old unpolarized signs](cut_speed_signs.json) with the same new frequency selector give +.578930. The [unfiltered low frequencies](cut_speed.json) give zero within .0000004.

**A whole pulse.** At N=32 translate the unit Gaussian by t in scaled lag. The predicted negative imaginary part for the opposite average, with R the independently measured half echo divided by N, is

    π/(2R) [exp(−(t−R)²/2) − exp(−(t+R)²/2)].

This follows by inserting sinc and integrating the two cosines. For each of ten independently tagged arms the peak bin agrees and the maximum discrepancy over all 771 stops is less than .00073 of peak height. Additional comparisons in both senses at both homes through 256 pairs give a maximum below .0014 against R=√2 |d|/N. This measures a smeared, ordered commutator profile on a line. Establishing a causal intervention, noncollinear shared events or proper time needs further comparisons.

**Resolution.** For error ε=10⁻¹² per terminal probability multiply 2√2 ε by the sum of coefficient moduli and by the sum of absolute lag weights divided by 2π. Expand the product bound and integrate against absolute test weights. This gives below 4×10⁻⁸ on the quoted polarized Gaussian readings. The echo error propagates with slope at most π/2 in R, by differentiating the angular average under the integral. This gives below 3×10⁻⁷ on the profiles. At fixed preparation these are required resolutions. Finite spectral and scaling errors are separate. The tests check both polarized responses by an independent 2048-point momentum sum and compare the measured spectra against the formula. Doubling the frequency grid density changes the complex profiles by less than 10⁻⁷ in the checked cases. The limiting argument is analytical. Lean checks the finite polarization, normalization and splitting identities.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/cut_carrier_signs.py --rer . --verify
.venv/bin/python -B -m "$m.cut_carrier" | cmp - "$d/cut_carrier.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_cut_carrier.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/CutCarrier.lean")
~~~
