# Two timed exchanges and a source reading on the same trials

**The trials in which both end pairs exchange messages twice still resolve the central change in total colour score.** At source amplitude 1/128 the change is 1/384 however many free sweeps intervene. Replacing four colours redistributes that score and changes the pressure. Storing them locally for the first exchange, with an extra coherent memory at each port, preserves the central preparation exactly until the score test.

[Receipt](score_clock_link.json) · [Calculation](score_clock_link.py) · [Checks](test_score_clock_link.py) · [Earlier clock with separate support](flag_clock.md) · [Three measurement stops](../row_26/one_visit.md#the-score-without-stationarity)

## 2a · Which events the holders compare

Use the [Level 4 six-holder guide](../row_26/six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Index 288–291–290–481–483–480 by 0 through 5. A serves 12 and 34. B serves 01, 23 and 45. Each holder counts continuing release records including waits. These are simulated follow-ups with the same exterior and common electric phase. The matched origin, equivalent copies, common colour bases, tag apparatus, local resets and long release are supplied.

Start from the [pooled central preparation](../row_26/central_record.md) ρ(t) = I/729 + tD with |t|≤1/128. D=−J/6 on the six words with one colour 2 among five instances of colour 1 and zero elsewhere. J reflects the marker position. Choose a nonnegative integer K.

1. At count zero, just before B, each of 0, 1, 4 and 5 supplies a fresh independent uniform colour as a message. Use one of the two input procedures below. Run B with 23 also live. On each end pair both holders read their own output in the message basis.
2. After completing that appointment, run K free sweeps A then B. At count 1+2K the next visit is A. Use fresh runs stopped for their **one score measurement** after another 0, 1 or 3 counts. At this stop all six read their colours in a fresh common basis chosen uniformly from the four [one-visit bases](../row_26/one_visit.md). Record all neighbouring matches.
3. Complete any intervening visits and at count 2K+4, just before B, repeat the four fresh messages and the two end-pair readings. All three score settings therefore have the same appointments. The score read may disturb the subsequent material. The second test replaces it at the four ports and needs no assumption about its later motion.

For own tag b and partner tag a the local answer law is (δₐ+δ_b)/2. An answer different from b gives the exact other tag. The partner then also received b. This influence is visible even before selecting successes. Blocking exchange leaves only b. The probability of confirmed two-way transmission on a pair is (2/3)(1/2)=1/3. All four pair exchanges confirm with probability **1/81**. This includes a second attempt independent of the score answers, since its four tags are fresh. On success the two tags must differ. A receiver with its own tag already known distinguishes two remaining alternatives.

Keep the misses and the two tag logs. Compare both the full sample and the trials with all four confirmations. Pool the actual tag values within each class. At the first appointment the old input is independent of the tag experiment. On either a confirmation or a miss the output on a given port alone is uniform after pooling. The two tags of a pair can remain correlated. The procedures below ensure the resulting preparation for the score test is the same in both samples. This avoids the [separation between informative and timed trials](flag_clock.md).

A [second design](../row_26/short_sort.md#timing-and-discrimination-on-identical-copies) postpones the source read until after both appointments. It gives the number of attempts needed with fixed windows and the cost of waiting for confirmations.

## 1 · What the first appointment preserves

**Reset.** Discard the four old colours. After the first B read, replace just 0 and 5 by independent uniform blanks. The remaining tags at 1 and 4 are independently uniform after the indicated pooling. For the old input tracing out the four sites kills the 05 and 14 coherences. In the central pair the remaining term commutes with its turn. The next A therefore sees I/729 plus t times

    (I₀₁/9) ⊗ D₂₃ ⊗ (I₄₅/9),    D₂₃ = −(|12⟩⟨21| + |21⟩⟨12|)/6.

**Memory.** Each of the four senders swaps its old colour into a private three-level memory prepared with its tag. After B it measures the port holding the new reply and swaps the original back, without ever reading the stored colour. This requires coherent storage and local swaps preserving all correlations. No communication between memories is used. For any fixed tags and answers the effective operation on the four stored colours is a scalar times identity, as checked on every input column. The scalar is the product of the two tag amplitudes. The material itself has undergone only the 23 turn. On the marker words J commutes with the 23 transposition, so that turn preserves ρ(t) even conditioned on every successful message value. Subsequent free A and B also preserve it.

This is a property of the specified preparation. The hardware replaces the two outer material interactions on that visit. It is an extra apparatus assumption to preserve colours and exchange them with local memory during the allowed window. Neither procedure accounts for the work or proper duration of the apparatus.

### How the observers recover the conserved number

At the three stops write pᵢⱼ = 1−2 Pr(equal) for neighbouring holders and d=p₀₁+p₄₅, b=p₁₂+p₃₄. The [finite three-stop identity](../row_26/test_three_stops.py) for any input at the selected A origin gives

    Q = 2d(0) + b(0) + d(1) + 2p₂₃(1) + b(3) + 2d(3).

For either procedure the first A-origin value is 16/3 + t/3. At the tracial reference every p=1/3. For reset, the only initial neighbouring odd slope is 1/6 on 23. Each central holder has score slope 1/6, since the isolated neighbouring half turn retains half this slope and its coefficient is two. All other score slopes vanish. For memory the [stationary formula](../row_26/one_visit.md) gives the same six at this origin.

The exact [transport identity](../row_26/test_one_visit_balance.py) gives Q_A before A equal to Q_B afterwards, and conversely for B. Hence induction gives **the same total at every K** in both procedures. The long-separation entry uses that proof. The actual small controls propagate all three measurement stops for K=0,1. Their independent test rotates all six outputs into each of the four bases and sums the matching reports. In the receipt each list of five probabilities follows the order 01, 12, 23, 34, 45. Up to 13 half turns appear in the calculation of any short control. Keeping the integer normalization to the end gives dyadic amplitude denominator at most 2¹³. A sum of column overlaps before normalization has absolute scale at most 81 by unit norms, safely within binary64 precision.

A bound ε on every match frequency costs 32ε on Q. For memory the central match alone changes from 1/3 to 511/1536. For either procedure ε=.00002 on each frequency in each preparation gives two-score error .00128, less than 1/384. The retained subset needs its own precision. These are exact predictions with resolution requirements, without a claim about the number of archived samples.

### A control against inferring the profile from Q

Use [the local balance](../row_26/stress_balance.md) for the unprobed sweep beginning at the specified A. All entries are slopes per t. Read from the end inward and reflect for the other three holders.

| Procedure | Free sweeps K | Site scores at A | Longitudinal pressure averaged over A and B |
|---|---:|---|---|
| Memory | Any | 0, 0, 1/6 | 0, 0, 0 |
| Reset | 0 | 0, 0, 1/6 | 0, 1/32, 3/32 |
| Reset | 1 | 0, 1/8, 1/24 | 3/128, −5/384, −1/64 |

For example the second site score is p₁₂(0)+2p₀₁(1) from the same matches. At t=1/128 its reset change after one free sweep is 1/1024. The total alone misses this redistribution. The pressure table is calculated from the local contact impulses on the unmeasured evolution. It does not identify the pressure of the apparatus.

## 2b · What timing follows for the shared history

Use the two confirmed appointments on 291 and 288, or on 483 and 480. Require fresh choices, causal delivery, no other communication for the tag and static intervals u and v per sweep for that pair in one reconstructed time. Require all local writes and reads, including memory operations, to fit in the same anchored B-to-B sweep at each station, with no pauses between sweeps. The complete intervention law gives change probability zero on equal tags and one half on distinct tags in both directions. Selecting coincidences alone would not establish delivery. The two local windows overlap at each appointment. With arbitrary epoch offset e and N=K+2 sweeps of separation,

    −v ≤ e ≤ u,       −v ≤ e+N(v−u) ≤ u,       N |v−u| ≤ u+v.

A bound δ on the extra relative delay between appointments weakens the last upper bound to u+v+δ. Arbitrary delays would remove the rate inference.

The [finite interval proof](EchoDepth.lean) gives v/u between (N−1)/(N+1) and its reciprocal for N>1. At N=2²⁰ the upper endpoint is 1048577/1048575. The same trials resolve a source response, and the memory version leaves the stationary profile intact up to the first score read.

This supplies overlap of the timing and source tests. The tag exchange uses substituted colours. Identifying their event windows and clock rates with those of undisturbed material remains a calibration premise. The [exterior prediction](../row_26/six_radii.md#what-gravity-would-predict) would require the change in proper durations at 288 and 291 as well. The inequality concerns assigned sweep intervals. It supplies neither proper seconds nor a measured gravitational shift or a light ray.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.score_clock_link"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_score_clock_link"
~~~
