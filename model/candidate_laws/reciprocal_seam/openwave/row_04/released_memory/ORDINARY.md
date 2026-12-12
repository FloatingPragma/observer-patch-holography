# What can the unmodified birth alone establish?

**One blank count on one contact bounds the recoverable information at all three.** Keep the ordinary input, the first wait and the unrotated detector on 1–3. Of 8,589,934,592 simulated copies, 8,553,968,580 return blank. Under the optical assumptions below, even with unknown positive gain, the best corrected overlap exceeds **0.94474 at every finite free wait**. The statement includes a pair correlated with an untouched reference.

The count calibrates the size of the loss. It cannot supply the phase corrections. The recovery uses both other charge reports and a frame for that wait. A joint response stored at fixed sites still passes. On the same law, a receiver whose records are compatible with a perfect charge reading at one endpoint cannot read the phase by itself. Thus the comparison distinguishes retention from delivery.

This is an exploratory reduction of the [earlier four-input analysis](README.md) on the same [simulated counts](readings.json). No new launch or physical measurement is claimed. [Reduced record](ordinary.json) · [Integer check](ordinary.py) · [Tests](test_ordinary.py) · [Optical inequalities](Memory.lean) · [One-count implication](Single.lean)

## What the observers need

1. The target is the two dressed words of the ordinary strict birth, including the translation of their seam. The trusted comparison identifies these words on one logical qubit by undoing their relative translation before tracing out the field. The two other pairs give classical charge reports b. No receiver gets a coherent copy of the field, the sender's input, or other side information. Fresh ancillas are allowed. Take all outcomes.
2. On the specified law both sharp words remain certain whenever prepared. The [native service checks](../../row_23/released_onset/controls.py) and [address proof](../../row_23/released_onset/PROOF.md) give this exact hypothesis. Assume a common linear quantum instrument across the sharp and ordinary inputs, the same continuing clock, both collar outcomes and the calibrated two return effects. Sharp retention would have to be checked with uncertainties in a physical device. Data on the ordinary input alone do not imply it.
3. Each operator in any branch b of that instrument is diagonal. For example, the sum of squares of all transitions from word 0 to 1 vanishes, so each summand vanishes. The diagonal output probabilities are p_b times the input 00 entry and q_b times its 11 entry. The 10 entry is multiplied by c_b with |c_b|² ≤ p_b q_b. The sums of p and q are each one. This derivation allows address-dependent report frequencies.
4. The ordinary input has equal amplitudes in the signed basis. For each b, subtract **both** nonblank counts from the blanks and divide by the total number of trials in the setting, including the other b. The first contrast minus i times the second estimates c_b. Thus two settings on the ordinary birth determine the multipliers needed below without an optical model at that wait.

## Why more elaborate recovery cannot improve the score

Allow a single-use classical encoder k(m|b) and any trace-preserving qubit decoder per message, with independent ancillas. The message depends only on b and the agreed protocol. Allow shared randomness independent of the trial. There is no prior entanglement with the encoder, collective coding or postselection. Write

    w_m = Σ_b k(m|b)c_b,       V = Σ_m |w_m|,       S = (1+V)/2.

For either pair of opposite equatorial inputs the difference of the pre-decoder outputs is block diagonal in m. Each 2×2 block has zero diagonal and eigenvalues ±|w_m|. No binary decision can exceed success S with equal priors, since the best effect takes the positive eigenspace. Any decoder followed by that input-basis measurement is such a decision. Its average squared overlap cannot exceed S, and its worst input cannot do better than its average. Random assignments mix deterministic partitions, so convexity gives the same upper bound as the best partition.

A phase correction aligning each w_m, then forgetting m, leaves populations intact and multiplies coherence by V. Equivalently, it applies identity with probability S and the sign flip Z otherwise. For any pure input including any untouched reference the squared overlap is

    S + (1−S) |⟨Z ⊗ I⟩|².

Balanced populations attain the minimum S. The maximum trace distance from the input, including any reference, is exactly 1−S. The mixture bounds it above, and a balanced input attains equality. No decoder can lower that maximum because the pure input projector already sees a discrepancy of at least 1−S for some input. This establishes the optimal half diamond distance on the reduced interface. The two terminal settings reconstruct the optimum. Implementing an arbitrary recovery rotation would require an additional calibrated operation.

## What can be verified at a fixed wait

| Target | Lowest four-message bound in ten banks | Three-message upper bound at a selected wait | Best guarantee obtainable from one common quadrature at a selected wait |
| --- | ---: | ---: | ---: |
| 1–3 | 0.98343910 | ≤0.927338 at 594 | ≤0.840034 at 1,024 |
| 10–11 | 0.97208896 | ≤0.907752 at 1,144 | ≤0.826779 at 594 |
| 25–66 | 0.97358263 | ≤0.919132 at 712 | ≤0.821578 at 1,144 |

The last column is a limit on inference when the optical model is withheld. For any one fixed equatorial direction, replace each c_b by its projection onto that direction. This defines another valid diagonal instrument with the same p and q and the same observed quadrature. Its best four-message score uses the sum of absolute projections. Even optimizing the common direction gives only (1 + max |Σ s_b c_b|)/2 over the 16 sign choices s_b=±1. The equality follows by choosing signs for the projections and then aligning with the resulting vector. One common quadrature therefore cannot certify the high score in every bank. Two suffice. Varying the direction with b or using a different multi-outcome detector changes the question.

The [integer calculation](ordinary.py) uses only u=1, sums signed counts, enumerates all six mergers and bounds lengths by integer square roots. The [joint sampling bound](PROOF.md#a-bound-that-allows-correlated-replacement-messages) covers all real components simultaneously, including these exploratory choices. Each true score differs by at most 2√2 × 0.0001, rounded up to 0.0003 before reporting limits. No assumption of equal measured frequencies enters this calculation. Projection of a noisy estimate onto the physical boundary is unnecessary.

## One calibration with the optical law

Now use the [chart proof](PROOF.md#a-chart-certificate-with-one-positive-calibration-wait). The first response matrix is θI because the transverse and longitudinal projectors sum to identity. Thus the other two reports can be ignored **for this calibration only**. No additional matter or voltage phase is allowed. The same positive scale θ multiplies both the phase and the vacuum loss. Put t=L₁/θ at 1–3. Its chart moments give t≥0.05468. At the other contacts the same geometry calculation bounds G/θ from above by 0.614, also valid at 1–3.

The first signed contrast is 1064750321/1073741824. Deduct 0.0001 for sampling of the ±1 contrast and a separate assumed 0.0001 systematic on that contrast. Use x=0.99142 as a lower bound. The sampling bound for this count alone is 2 exp(−2³³ × 10⁻⁸ / 2) < 4.45 × 10⁻¹⁹. A union bound over all 960 settings including the controls is below 4.28 × 10⁻¹⁶. The systematic allowance here is in contrast units, half as large in blank probability.

    x ≤ exp(−tθ) cos θ,        x(1+tθ) ≤ cos θ ≤ 1.

The second inequality forces θ<1/2 and excludes high-gain phase aliases. Over this interval cos θ ≤ 1 − 11θ²/24. Hence

    (11/24) θ² + 0.99142 × 0.05468 θ ≤ 1 − 0.99142.

At θ=0.09 the left exceeds the right by 0.000011476104 and increases thereafter. Thus θ<0.09. At each contact and every wait, loss is at most 2G, giving S > 1 − 0.09 × 0.614 = 0.94474 with both reports. The [Lean proof](Single.lean) starts from the optical reading and rational chart moments. A changed gain that quadruples θ gives first contrast 0.92649 and fails. Removing mutual phases gives 0.99163 and passes. The first count cannot establish that other messages are necessary. The later records do that. With the gain unknown, zero positive waits cannot suffice because changing it preserves all zero-wait readings.

## When the background phase is unknown

The one-count estimate above assumes the reference phase. In the [absolute electric preparation](../charge_release/PROOF.md), the first phase at a stationary seam with gradient E is θ(1 + 2E/3). A changed-gain control with the nine balancing charges on 8, 9 and 12 through 18 has E = −1.94604644 at 1–3. Multiplying the common scale by 3/2 gives θ = 1/8, yet the contrast 0.99194369 passes the one-count threshold. This exploratory counterexample defeats the extension of θ < 0.09 to unknown backgrounds. It does not by itself show a failure of 0.94 retention.

Measure both quadratures on matched copies of the ordinary input at the same first wait. The preceding count bank gives (0.99162601, 0.08285738) and the new balanced preparation gives (0.99266254, −0.06932266). Each length exceeds 0.9950. Deduct 0.0004 in length, allowing 0.0003 for the joint count error above and 0.0001 for assumed systematic error. This requires a stable common phase, calibrated orthogonal settings and unchanged amplitude law. With v the true length, the unknown angle cancels.

    v = exp(−tθ) ≥ 0.9946,     v(1+tθ) ≤ 1,     t ≥ 0.05468.

Thus θ < 0.1. At every pair and wait the chart gives G ≤ 0.614θ and loss ≤ 2G. Consequently S ≥ (1 + (1−G)²)/2 > 0.94048. The [Lean implication](../charge_release/Calibration.lean) and [count test](../charge_release/test_release.py) use the same units. This is recoverability with both reports and an appropriate phase correction at each wait. The two readings do not predict the later phase frame.

## Why the phase has no independent distant reader

For any compatible pair of terminal measurements take an endpoint's guess j of the sharp word and a remote observer's result k. The joint effects on the input have diagonal entries p(j,k|0), p(j,k|1). Positivity limits their off-diagonal magnitudes to the geometric means. For opposite phase inputs the total variation distance of the remote distributions is at most the sum of these magnitudes. Cauchy–Schwarz first sums over k at fixed j, then pairs the correct with incorrect probabilities for j=0,1. With equal-prior endpoint success p, the distance is at most 2√(p(1−p)), giving remote guessing success at most

    1/2 + √(p(1−p)).

This needs the same channel for the sharp and phase inputs, all outcomes and compatible records before the local return. A single perfect endpoint, p=1, suffices to exclude any such remote phase reading. A joint measurement that consumes that endpoint or an intervening controlled exchange is a different experiment. The [two-round emitter](../../experiments/same_load_signal/receiver/README.md) gives an example in which a phase is sent by radiation.
