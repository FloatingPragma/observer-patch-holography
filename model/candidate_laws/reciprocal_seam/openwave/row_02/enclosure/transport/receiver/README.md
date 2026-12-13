# Can a pulse change the return of a distant pair?

**Yes.** After 5 and 21 restore both stocks, their pulse changes a terminal sign at 14–32. No one operates on the opened pair during the wait. One charge location remains as likely as the other. Reversing both contacts gives a second comparison sensitive to a difference of material prices. The common price of a lower remains free.

[Readings](readings.json) · [Replay](measure.py) · [Independent field check](test_receiver.py) · [Empty receiver](../transfer/README.md)

## What the observers compare

Use the [two contacts and six colours](../../../../row_04/two_returns/README.md) on the complete Level 1 chart of observer 0. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies enrolment. These are exploratory probabilities calculated on fresh copies. The Level 202 identification remains separate.

Start with a lower at 5, upper at 21, double at 14 and vacancy at 32. Keep colours at 7, 23, 24, 15, 29 and 35 and uppers elsewhere. Supply the stationary gradient and transverse ground. Hold the opening one count. Either leave 5–21 alone or exchange, advance once and exchange back. The sender supplies work **11/180** above idle in the [OW-02 units](../README.md) with squared readings divided by 36. Every outward sum returns. Reverse the initial 5–21 labels for an opposite pulse, using its own gradient and idle comparison.

Now let 14–32 open once. Keep both private coin alternatives. Use matched continuing [record counts](../../../../../SPEC.md#declared-construction) from that event. At the appointment ask whether the [coherent inverse](../../../../row_04/capture/PROOF.md) returns the starting blank. X is that probability. For Y first multiply the moved word by −i on a fresh copy. Both settings retain every trial. No sender report enters. The clock, preparation, hold, inverse and phase axes are supplied.

| Sender lower | Receiver double | X idle at 1,024 | X pulse | Y idle | Y pulse |
|---|---|---:|---:|---:|---:|
| 5 | 14 | .982871 | .983066 | .526780 | .523004 |
| 21 | 14 | .981253 | .981611 | .452278 | .456042 |

At five shared appointments in both receiver orientations, the idle comparison with the sender lower at 5 reproduces the [original calculation](../../../../row_04/two_returns/result.json) conditional on 5–21 staying. A separate charge check before inversion gives move probability 1/2 throughout. Copying that address into an unread register gives X = Y = 1/2. So does preparing only the stationary stay word with its matched coin, omitting the opening. The latter gives move probability zero.

## Separate the arriving field from a price

Write z = (2X−1) + i(2Y−1). For signed sender and receiver writes a and b in the [oscillator coordinates](../../../../row_04/quantum_flight/PROOF.md), free multipliers R and stationary move cost Δ, the displacement overlap gives

    z_idle = exp[Σ |bⱼ|²(Rⱼⁿ−1) − inΔ/3]
    u = (R−1)a
    arg(z_pulse / z_idle) = 2 Im ⟨Rⁿu,(Rⁿ−1)b⟩.

The total angle stays below 0.030 radians in magnitude by 2|Im ⟨u,b⟩| + 2Σ|uⱼbⱼ|. Independently, sum the incident electric differences at 14 toward 32 before each count and multiply by −1/18 for the forward opening. The first three differences vanish. The fourth is 2/528525, giving −1/4756725 radians. The predicted shift reaches −.00781858 at 1,024. The check propagates seam and face readings independently of the detector probabilities. No sampled precision is claimed.

Reverse the initial sides of **both** pairs. The exact stationary bills agree on opposite diagonals and both writes reverse. All field factors therefore agree. Assume stable axes, matched clocks and additive material costs M contributing phase −M/3 per count. Put δ = (L₃₂−U₃₂) − (L₁₄−U₁₄), using letters for those extra costs. The two contrasts obey

    z(5,14) / z(21,32) = z(21,14) / z(5,32) = exp(−2inδ/3).

Use the first idle ratio at one count with |δ| < 3π/2. A planted 1/12 on the lower at 32 predicts −1/2 radian for both ratios at nine counts, with and without the pulse. All four checks agree within 4×10⁻⁹ in complex ratio after rounding the probabilities. A differential detector drift could imitate the result. Comparing pulse to idle alone cancels even this planted price. Pricing the lower equally at both ends gives the same answers as zero on every comparison. Each history keeps the donor and one receiver lower throughout the wait.

From RER, omit `--mounted` for the bundled chart alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.receiver
python3 -B -W error -m "$m.measure" --mounted
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_receiver"
~~~
