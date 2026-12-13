# Which charged line can change a delayed comparison?

**Both waves miss the lowest charged line on this guide for every incoming preparation.** The holders resolve .848062 radians per sweep instead of .252680. A one-link driver and receiver restore the lower line. At one sweep the delayed response changes the magnitude of a measured interference signal. No scalar interaction phase independent of the mobile charge can account for it. For simultaneous probes a sixfold difference of raw angles disappears when the return circuits are included.

[Terminal frequencies](charged_onset_echo.json) · [Experiment](charged_onset_echo.py) · [Independent rotations](test_charged_onset_echo.py) · [Calibration](mixed_scale.md) · [OW-23](../row_23/README.md)

## One charge, two pulse times

Use the first six [balanced holders](mixed_scale.md#preparation-and-rulers)
14, 32, 35, 34, 73 and 53. Level 1, seed 2026120113, release
`20261203-electric-seams-v1`, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`
supplies the wiring and order. Retain all eleven colours, one mobile
lower, the exterior compensators and all writes of that experiment.
Park the last six holders and the faces. Each live holder counts three
continuing records per sweep, including waits. The active cuts are (3),
then (2,4), then (1,5). Use fresh simulated copies with equal coherent
amplitudes for the six lower positions.

The [neutral ruler](mixed_scale.md#forecast-from-two-charged-readings)
fixes the two profiles h at π/3 and 2π/3 per link,

    broad (1, 1,0,−1,−1)       fine (1,−1,0,1,−1).

Supply t h by integer circulations on the [same returns](mixed_scale.json)
for one first count and undo them. The driver acts at count 1, with
t = 0 or 9. After n complete sweeps from release use a receiver on
count 3n+1. In two coherent arms apply t = 0 and 9 respectively and
align the writes without reading the lower or retaining an arm mark.
Include all exterior prices. For outputs a and b, the two plus
probabilities ‖a+b‖²/4 and ‖a−ib‖²/4 give the real and imaginary parts
of Z = ⟨a,b⟩ after doubling and subtracting one. Call the two overlaps
Z₀ and Z₉ by the earlier driver. The experiment requires stable phase
and circulation control. All visits go forward.

## What would a matter-independent phase require?

Let U be the undriven sweep, Dₜ the extra phase for one pulse. Cut
three is dark. Its exchange commutes with every illuminated field.
At lower position i = 0,…,5 the phase is exactly

    Dₜ(i) = exp{−iχ [2t ⟨E(i),H⟩ + t² L]},
    L = ⟨H,H⟩,

where H includes every signed return edge of h and E(i) the balanced
writing including the exterior. The i-dependent part of the bracket
is 8t times the sum of h up to i. This follows from the +4 change of
the field on the crossed cut. For incident vector v the terminal
overlap after driver t is

    Zₜ = ⟨v,Dₜ† R Dₜ v⟩,      R = (Uⁿ)† D₉ Uⁿ.

If a delayed interaction supplied a single extra phase for every
incoming charge, polarization would give D₉† R D₉ = exp(−iδ) R.
The traces agree and |tr R| = |tr D₉| exceeds five here. Thus δ must
vanish modulo 2π. A change of magnitude on **one input** already
excludes any such scalar, even without the trace calibration.

| Receiver | Modulus Z₀ at n = 1 | Modulus Z₉ at n = 1 | First positive line | Modulus of its coefficient in Z₉−Z₀ |
|---|---:|---:|---:|---:|
| Broad | .857258 | .902386 | .848062 | .190798 |
| Fine | .951230 | .970364 | .848062 | .011047 |
| First link only | .969806 | .956896 | .252680 | .020472 |

The last row uses h = (1,0,0,0,0) at both times to check visibility.
Marking the initial lower position destroys the entire delayed
difference. Every diagonal element of R is unchanged by D₉. More
generally this holds for any initial incoherent location mixture.

There is also a restriction beyond these two pulses. In a complete
finite sector of dimension d, let Fₓᵧ include arbitrary histories of
electric shifts xH + yJ with unchanged exchanges, alignment and duration.
If F₀₁† F₁₁ = exp(−iδ) F₀₀† F₁₀, taking determinants gives

    d (δ − 2χ Σ_counts ⟨H,J⟩) = 0 modulo 2π.

Indeed each determinant is the exponential of minus i times the sum of
generator traces. The mixed difference of their electric squares is
twice the overlap per word. This assumes **all** control phases are
included or separately removed. A scalar relation continuous throughout
a strength ramp from zero fixes the root. At isolated integer settings
the determinant alone leaves d choices. A selected dressed line or a
smaller output space need not obey this restriction.

## Why the first line disappears at both pitches

Reflection reverses positions. Each free matching respects it. In a
basis pairing positions (0,5), (1,4), (2,3) with equal or opposite
signs, the sweep up to a scalar is

    G₁₂ G₂₃ diag(1,1,c),    c = 1 even, −i odd,

where G mixes the indicated pair with diagonal (1−i)/2 and off-diagonal
(1+i)/2, using one-based indices. The [first charge gap and one
detuned visit](mixed_scale.md#forecast-from-two-charged-readings)
supply g = π/4 and χ = 1/108 on the calibrated branch. Multiplying
out gives even and odd characteristic polynomials

    (z−1)(z²+3iz/2−1),       (z+i)(z²+iz/2−1).

The even angles are 0, b, π−b and the odd angles a, π/2, π−a with
a = asin(1/4), b = asin(3/4). Although a is the smallest spacing, the
receiver sees only differences within a parity. The two cumulative
profiles are (0,1,2,2,1,0) and (0,1,0,0,1,0). Both make Dₜ reflection
even at **any strength**. The smallest allowed positive difference is
b. This exclusion holds independently of the earlier pulse and initial
charge coherences as long as they are fixed across delays. It concerns
the linear complex overlap before any nonlinear display of its magnitude.

For a check take all 23 distinct signed differences ω including zero.
At delays 1 through 32 recover the coefficients of exp(−inω) in Z₉−Z₀
by the left inverse of this exponential matrix. The table uses this
sign convention. The separate stop at sweep **47** gives moduli .286580,
.142991 and .022973 of the difference in table order. All agree within
10⁻¹¹ with the extrapolation. The source calculation also predicts both
absolute port readings at every stop from the three pair rotations
and the pulse formula. The settings were chosen in exploration.

## Same-count control

Place both probes on one first count. Use unit strength for each.
Compare t = 0 against 1, then 1 against 2. Their complex overlaps
differ by the factor exp(−2iχ L) on every input because
D₁† D₂ = exp(−2iχ L) D₁. The ratio requires nonzero visibility.

| Wave | Internal power | Return power | Measured angle cost | Angle divided by 2L |
|---|---:|---:|---:|---:|
| Broad | 4 | 11 | .277778 | .00925926 |
| Fine | 4 | 87 | 1.685185 | .00925926 |

Sum the oriented currents on each edge **before** squaring. The
circulations of individual cuts can cancel or reinforce on the way
back. This comparison checks a common coefficient for the complete
circuit on the branch 0 < 2χ L < π. It cannot separate different
interior and exterior laws by itself.

**Resolution.** With 10⁻⁴ absolute error on each binary rate let
ε = 2√2 × 10⁻⁴ bound one complex overlap error. The direct visibilities
exceed .998, giving price error below asin(ε/.998)/15 < .000019.
The delayed magnitude increases on both waves exceed .0185 after
subtracting 2ε. For exact calibrated frequencies the inverse row
sums are below 1.50 and the extrapolation row sum below 5.39. The
coefficient errors are below .00085 and the held comparison costs
less than .00362 including its measurement. These are required
precisions with exact preparation, chart and timing. A delay-dependent
phase or imperfect alignment can add frequencies.

For the balanced guide of N holders, the [dispersion](local_onset.md#why-one-endpoint-suffices-here)
gives the first transition as π/2 − 2 asin(cos(π/N)/√2). The
[endpoint comparison](mixed_scale.md#forecast-from-two-charged-readings)
gives .252680 on six holders and .0670375 on twelve, in radians per
sweep. This gap tends to zero as the guide grows.

The detected line is a transition of one prepared charge. No ordering
by rest mass or onset of a physical coupling follows. A delayed
interaction with a selected charged environment remains possible. It
cannot here be represented by an extra phase that leaves the relative
operation unchanged for every such input.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.charged_onset_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_onset_echo" "$p.test_mixed_scale"
~~~
