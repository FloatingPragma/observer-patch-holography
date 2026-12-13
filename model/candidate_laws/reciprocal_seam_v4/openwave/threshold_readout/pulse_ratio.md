# What price survives a change of the moving spectators?

**Holder 32 alone recovers 1/108 on both wavelengths, even when its charge contrast reverses sign.** A second comparison using exchange signs tests this inference separately at all four illuminated cuts. A control raising only the fine-wave price by 25% is visible there. It also exposes a failure of the single-holder inference.

[Raw readings](pulse_ratio.json) · [Calculation](pulse_ratio.py) · [Controls and aliases](test_pulse_ratio.py) · [The three preparations](charged_onset.md) · [Local receiver on identical colours](vertex.md)

## A pulse, then an ordinary charge report

Keep the three selected mixtures of two mobile lowers among colours 1,1,2,2 on 14 → 32 → 35 → 34 → 73 → 53. Use the same exterior, aligned continuing counts, +i port and release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. The prepared pulse and coherent comparisons are supplied.

During count one apply integer x times either cut profile h. The [neutral comparison](dressing.md#a-source-and-a-receiver-on-the-same-guide) sets the wave numbers independently.

    Broad  (1, 1, 0, −1, −1)    k = π/3
    Fine   (1,−1, 0,  1, −1)    k = 2π/3

Close each circulation along its measured bypass and undo it before count two. On one set of copies ask at count two whether 32 reports a lower. On separate copies immediately after removing the pulse at count one ask for the odd sign of a single exchange, including its write, on cut 1, 2, 4 or 5. All outcomes enter the respective means within the selected port. The receipt lists these four sign probabilities then the lower probability. The settings are first negative then positive amplitudes 9,19,28,38.

For any one of these readings let D(x) be the frequency at +x minus that at −x. At 32 the three broad-wave D(9) are −.009017, +.005221 and +.039798. The fine wave reverses all three. The response coefficient can be extracted without knowing the mixture weights, the +i port, the exchange angle or the low lines.

## Eliminate the unknown launch

Suppose the internal electric price is EᵀKE with K symmetric, possibly plus a fixed linear term. The pulse adds 2x EᵀKh plus terms common to every placement. Only cut 3 exchanges at count one. Provided (Kh)₃ = 0, the extra term commutes with that visit. The return phases are common and disappear from each probability.

Exchanging a lower with one of the positive reports changes a single cut by four. All other exchanges preserve every electric reading. Thus conjugating the cut-j odd projector by the pulse introduces only factors 1 and exp(±iαⱼx), where αⱼ = 8(Kh)ⱼ. For every common input,

    D(x) = b sin(αⱼ x).

The unknown real b absorbs all incoming coherences. This also holds at count two for the lower at 32 with j = 2 on the registered rule. On that count only cuts 2 and 4 exchange. The cut-4 rotation commutes with the question at 32 and factors away. Within each remaining cut-2 pair the question has only diagonal entries and a single pair of exchange entries when pulled back. This last argument needs a local visit and can fail for coupled cuts.

Let C = D(38)/(2D(19)). For a resolved denominator C = cos(19α). First test the shortest candidate |α| = acos(C)/19. Predict both reserved differences by D(x) = D(19) sin(x|α|)/sin(19|α|). All 24 exchange tests and six single-holder tests on the registered guide give |α|/8 = 1/108 and both differences agree within 10⁻¹². The held settings were explored on this law.

**Branch control.** A shift by 2π/19 leaves the two training differences identical. The held settings distinguish that example. With all four differences set V = [D(28)−C D(9)]/D(19). Then V = cos(9α), and 19−2·9 = 1 gives

    cos α = C(2V²−1) + 2V [D(9)/D(19)] (1−C²).

Thus all four together resolve the magnitude through π, still blind to a whole turn or simultaneous reversal of α and b. A uniform mixture of the 90 words stays uniform and gives zero differences. It supplies no price.

**Finite precision.** Take each recorded probability within 10⁻⁷, independently. The [interval test](test_pulse_ratio.py) encloses each difference within 2 × 10⁻⁷ and computes r = acos(C). Since 0 < r < π, every candidate magnitude in [0,π] belongs to r/19 or (2πj ± r)/19 for j = 1,…,9. Evaluate both held differences on every interval. All 18 longer alternatives miss at least one reading by more than .00142 on the registered guide and on the four sign detectors of the changed-price control below. Only the shortest candidate survives. Even the six failed holder-32 trials of the control exclude every longer alternative by more than .00114 and the shortest by more than .000039. Thus no alias repairs that failure. The remaining whole-turn equivalence is exact for integer pulses.

**Orientation.** On the short branch the same sign analyser has the same b on both waves. The ratio of D(19) signs fixes the relative sign of the two components on each cut. The tests do not independently fix every absolute sign. At the exact equal magnitudes within each wave, symmetry and strict positivity on the two-wave span select one orientation. To see this, write the two responses as positive multiples of the respective profiles times one common diagonal of four unknown signs. If the multiples differ, symmetry requires the signed sums on the outer and inner pairs to agree. If equal, the sum and difference profiles separately probe the outer and inner pairs. In either case positivity requires a strictly positive sum on each pair, so both signs there are positive. This extra assumption concerns the ideal orientation. The finite errors below bound magnitudes.

## When the single-holder reading fails

Change the price by (h_fine · E)²/1728 on **every** count, including the port preparation. Keep the prior weights fixed. The new interaction increments the fine eigenvalue by 1/432 and leaves the broad one unchanged. The count-one sign readers recover 1.25/108 and 1/108 and pass the held tests. The new interaction couples simultaneous transfers on cuts 2 and 4. At 32 the held D(28) now misses by .00003999 to .00011550 in absolute value, including a failure on the broad wave.

At absolute error ε = 10⁻⁷ per selected probability, all nominal |D(19)| exceed .0048 and |C| < .20. Hence C costs at most 1.4ε/(.0048−2ε) < .00003. Throughout the resulting interval sin(19|α|) exceeds .979. The inferred magnitude |α|/8 costs less than 2 × 10⁻⁷ on the short branch. For the held residual, add the error of the measured D(28), the propagated D(19) error and the change in angle. With |D(19)| < .064 this costs less than

    2ε(1+1/.979) + .064 |Δα| (28/.979 + 19/.979²) < .000006.

These are sensitivity requirements at fixed settings and equal preparations, with no claim of achieved sampling precision. The method isolates a one-count electric response. The [later transmitted interaction](charged_onset.md) can change sign at the same local price. These tests do not identify the lightest charged excitation or a universal change of effective coupling for [OW-23](../row_23/README.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -m "$p.pulse_ratio" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pulse_ratio"
~~~

Omit `--mounted` to use the deposited chart.
