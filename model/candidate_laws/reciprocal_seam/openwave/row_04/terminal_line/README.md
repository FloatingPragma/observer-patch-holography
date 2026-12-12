# Can one final reading test for one quantum?

**[Can one contact recognize the whole opening?](../whole_opening/README.md)** At 26 Level 202 openings two holders compare the final voltage, location and exchange sign on fresh copies. Keeping every trial gives at least 98.80% joint agreement with the predicted charge and wave in simulated counts. With no other local writes, no fixed choice of line coordinates for each address makes both readings separable at successive counts. All 156 adjacent pairs tested pass. The two addresses stay fixed. Free matter travel remains open.

**The two holders need just one final electric comparison per copy.** Randomly choose one of eleven stopping times. Score how often their shared reading falls in a range favoured by one quantum. On fresh simulated copies the lower bound is **91.03%** for exactly one quantum on this line given a corrected release. No extra oscillator, number counter, energy ceiling or assumption about an occupation tail enters the receiver.

The release succeeds on about **0.22% to 0.29%** of attempts. With a permanent early copy of the address the conditional probability is at most **68.50%** by this instrument. The stronger 2.42% prediction in the [five-pulse comparison](../local_current/README.md) uses the specified preparation. The bounds here use the terminal scores and calibrated propagation, permitting arbitrary incoming signals. Both experiments concern the same single line.

[Schedule](DESIGN.md) · [Data](result.json) · [Replay](measure.py) · [Full detector proof](PROOF.md) · [Integer certificate](bound.py) · [Independent checks](test_terminal.py) · [Scalar inequalities](Terminal.lean)

## A comparison the holders can make

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [archived common contacts](../confined_birth/README.md) cover 26 identified openings, 14 transfers and 12 zeros. The replay checks 292 signed links against the archive on request. The later readings are simulated. A sharp archived write cannot serve as an unmeasured coherent input.

1. Use the [same opening and original-address flag](../local_current/README.md#what-to-compare). Reproduce either collar, every combination of the other local sharp writes (41 patterns in total), and the same zero reference. After one comparison apply the c1 return either directly or with the moved branch advanced by 1/12 radian. Keep all attempts. The flag precedes the choice of receiver delay. In another bank keep a distinguishing record of the address.
2. Allow 0, 1, 13, 150 or 1,024 continuing free counts on the holders’ matched c3 and c6 clocks. At each such age choose an additional 0 through 50 comparisons in steps of five with the fixed weights in the receipt. There is no intervention during this extension. Require the same calibrated rotation for these 50 comparisons for every alternative under test. The instrument allows an arbitrary line input at the start of that window. An untrusted change of the evolution *inside* the window can bias the estimate.
3. At the end ask the two holders for their opposite signed electric readings on the shared contact j. Align the signs and subtract the calibrated steady part G. Divide by the standard deviation σ of the blank line. One copy gives just one real number X. Award a point with probability X² exp(−X²/2)/.736. The score S is .736 times the point fraction. Multiplying the raw readings by a fixed function and averaging directly gives the same expectation. Either method limits the influence of outliers.
4. Compare a second zero on separate banks. Take the average of the two predicted sharp-branch means at the chosen wait and subtract it from X before scoring. Measure it independently on early-marked copies or compute it from the calibrated writes. The receiver never chooses a centre by maximizing the observed score.

## What is subtracted?

Use u,d,N,p,ν,R and the phase convention of the [local oscillator calculation](../local_current/README.md#recovering-the-oscillator). Let J be the optional sharp move at j in thirds, H the other signed writes, X₀ = dⱼJ and w = dᵀH. The return restores the stationary translation from j. Thus

    G = −dⱼ w/(7N),          σ² = 63p/ν,
    (Eⱼ − G)/σ = q B + conjugate(q) B†,   q = (ν − 7i/6)/√7

at release. Multiply q by R each free comparison. This follows by inverting the two real oscillator axes in the earlier proof. For a nonzero steady reference include its reading in G. A second implementation uses dⱼ dᵀE/(7Nσ) at the same appointment. It needs the simultaneous signed readings around the two faces. All are electric and commute. This combination rejects any stationary contribution by incidence. Unknown changing backgrounds on the same line remain part of the measured signal.

Put a = X₀/√(36 · 7Nν), b = w/√(36 · 7Nν), u₀ = Rb and v₁ = u₀+(R−1)a. The second zero is Re[q Rⁿ(u₀+v₁)] at age n. It corresponds to translating the oscillator origin by (u₀+v₁)/2. Thus this score measures one quantum relative to the **midpoint**, while the first measures one quantum relative to the original ground. The displaced corrected preparation is an odd superposition of opposite coherent amplitudes, with one-quantum probability γ/sinh γ for γ = |v₁−u₀|²/4. This is a separate prediction, unused in the bound.

## Checks and sensitivity

The [simulated banks](result.json) give simultaneous 99% limits over 903 comparisons. These numbers include .0001 absolute allowance per score and .001 per sine mean. Calibration of the zero, gain and time evolution within that budget remains a condition.

| Bank | Verdict given release |
|---|---:|
| Corrected, original ground | at least 91.03% |
| Corrected, midpoint | at least 98.74% |
| Plain, original ground | at least 59.34% |
| Address recorded early | at most 68.50% |
| Two quanta about the tested centre | at most 61% |

A constant recording can mimic a score. On the original ground use independent copies to read sin(X/2) at 0 and 5. The smallest lower bound on the absolute change exceeds .01762. A stopped input with constant background gives zero. These settings were chosen after inspecting the predicted means. This rules out this control, leaving an externally programmed replay open.

One bank uses 2³¹ attempted launches per corrected setting, sampled as aggregate binomial counts. These are design calculations, with no claim that billions of simulations or physical runs were performed. For m flags the score radius is .736√(log(2 · 903/.01)/(2m)). At 10,000 flags this is about .0181, and at a million it is about .00181. Full attempts, flags and point counts are kept per bank. A sine row holds attempts, flags, positive signs, predicted mean and error including calibration. Probabilities, signed means, offsets, scores and limits have unit 10⁻¹⁰. The 11 values in each scores array are predictions at individual delays. The experiment samples their weighted mean.

The verified finite step preserves the number comparison at all subsequent matched free counts, carrying the midpoint with its predicted rotation. This is a measurement of a confined excitation on one line. It needs the c1 source, calibrated c2–c6 comparison and continuing records. No free movement of a stock or identification of the complete radiation outside this line follows. OW04 retains its radiative grade.

From the research root run the following, adding `--mounted` to the first command to check the original openings.

    python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.terminal_line.measure
    python -B -m pytest -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_04/terminal_line
