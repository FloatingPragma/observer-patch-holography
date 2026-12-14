# A short test of the weak central source

**An exact detector can use a single exchange visit after three local pulses.** Keeping one more detail in the terminal report makes a weak source change measurable with far fewer repetitions. Under the specified preparation model a longer detector reaches the best possible accuracy for any given number of independent copies. These are decisions between two known preparations, not an estimate of an arbitrary mass.

[Circuits and controls](test_short_sort.py) · [Sample calculation](short_sort.py) · [Receipt](short_sort.json) · [Risk tests](test_short_risk.py) · [Primary observation window](../slice202/window.md)

## 2a · The comparison

Use the same [six-holder guide and pooled preparation](central_record.md#the-same-small-change-on-the-full-reference), Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up, with independent equivalent copies. Keep all 729 words. Hide the launch choices from the detector. Let J reverse positions on the six words containing a single colour 2 among five 1s, and vanish elsewhere. The preparation is

    ρ(t) = I/729 − t J/6,   |t| ≤ 6/729.

The [end reading](boundary_read.md) and the [clock experiment](../row_27/score_clock_link.md) test this same family. The ordered colour sum of the central pair is 2+t/3, and the six-holder total is 16/3+t/3. Those equalities require the preparation model. The new detector distinguishes t=+1/128 from zero or from −1/128. These tests use equal prior probabilities, with one unknown arm held fixed for the entire series.

Label 288–291–290–481–483–480 by 0 through 5. Supply [common transported phase settings](../row_27/port_pulse.md) and a controller that selects exactly the addressed sites without changing the other colours. At a B origin give colour 2 at 290 three supplied +π/6 pulses. Run B normally on 01,23,45. Every holder measures in the original colour basis. Compare the complete six-letter answer. The plus report is a lone marker at 481 and the minus report a lone marker at 290. Every other outcome counts as a null. Removing the pulses or applying them equally at every address gives identical distributions for the two arms. Discarding the four outer letters would admit extra multi-marker backgrounds.

To resolve all three pairs, first apply parallel full swaps on 12, then 01/23/45, then 12/34. Each round uses two half turns with other contacts held. The new order of original labels is 2,3,0,5,1,4. Pulse sites 0,2,4 in parallel as above, then run B and compare all six answers. A single marker on an odd site gives plus and on an even site gives minus. Count the supplied holds, controls and alignment separately. The short version has one contact layer and three pulse slots. The longer version has seven contact layers and three pulse slots. Neither includes preparation, logging or reset time. An exhaustive search over disjoint full-swap rounds confirms three rounds are shortest for this routing class.

**Why keep the routing separate?** The [quarter-phase obstruction](test_short_sort.py) excludes a sharp three-pair reading at any ordinary B,A,B,… stop with only quarter-turn phases and terminal computational colours. After clearing one denominator 1+i per layer and reducing modulo 1+i, every phase and parity sign is one. Sorting would require each row to equal its reversal. Successive pairs of layers keep a row 111100 or its reverse, which violates this condition. This does not cover independent π/6 increments or general detectors.

## 1 · What information survives?

In the two positions of a pair, the phase i on the left followed by the half exchange (I+iS)/(1+i) sends the symmetric marker to the left and the antisymmetric marker to the right, up to phases. Every operation preserves the colour counts. With m=1 or 3 resolved pairs, the probabilities are

    p₊ = m(1/729+t/6),   p₋ = m(1/729−t/6),   p₀ = 1−2m/729.

The [circuit check](test_short_sort.py) acts on all 729 input columns including the complement. For m=3 these outcomes resolve the three eigenspaces of J. Conditional on each outcome the distribution within the space is independent of t. This proves optimality even against a joint detector on n independent preparations. In the common product eigenbasis all preparations are diagonal. The probability of any detector answer is a sum of the eigenword probabilities times the corresponding diagonal entries of its positive effect. Those entries constitute a probability rule independent of the arm. Thus the recorded labels can simulate every such detector. Launch records containing additional side information are excluded.

### How many attempts?

The informative count k among n trials is binomial with probability 2m/729 on either arm. Conditional on k, the number j of plus reports is binomial with probability 499/512 on the target, 13/512 on the opposite arm or 1/2 on the uniform arm. Choose the larger likelihood, tossing a fair coin on ties. For opposite signs this amounts to a majority vote. All trials count, including the chance of no informative answer.

| Alternative to +1/128 | Readout | First n below 5% average error | Error at n−1 | Error at n |
|---|---|---:|---:|---:|
| −1/128 | Central pair | 939 | 5.00963% | 4.99804% |
| −1/128 | Three pairs | 313 | 5.00642% | 4.97167% |
| Uniform | Central pair | 2,552 | 5.00102% | 4.99774% |
| Uniform | Three pairs | 850 | 5.00841% | 4.99853% |

The calculation sums exact integer likelihoods through k=48. The omitted probability is below 10⁻²⁴ on both sides of every threshold. An additional trial can always be discarded, so the adjacent inequalities prove the minima for these readouts. The opposite-sign errors are symmetric. Against uniform at 850 trials, the miss rate is about 3.94% and the false positive rate about 6.05%. Do not read the average as a bound for each arm. At one copy even an optimal detector against uniform succeeds only with probability 1/2+1/512. Additional waiting or repeated processing of that same copy cannot beat this limit without new information about the preparation.

### A comparison that loses the signal

Use the [three-bit end record](boundary_read.md#which-entropies-balance), including basis and failure, for +1/128 against uniform. The reference success masks have probabilities (8,4,4,2,4,2,2,1)/27 conditional on success. From the four complete mask distributions the single-trial χ² divergence is 5/3623878656. For n independent trials, 1+χ² multiplies. Cauchy bounds total variation squared by a quarter of the resulting divergence. With x=nχ²<1 the binomial sum is bounded by the geometric series, so

    TV² ≤ x/[4(1−x)],     optimal average success = (1+TV)/2.

Even **13,952 independent attempts** would give less than 50.11% accuracy. This upper bound concerns the three-bit record alone. Full colour tomography retains other information. Exactly balancing two entropy derivatives need not make either change easy to detect.

### Timing and discrimination on identical copies

Take the [two tag appointments](../row_27/score_clock_link.md) at count zero and count 2N. At **both** appointments use coherent memory, without any intervening score read. Finish the second B-to-B window with the usual A, then attach the detector at count 2N+2. At each appointment the original four end colours are restored on every tag branch. The central turn alone preserves ρ(t). Free layers preserve it too. Thus the detector has the same probabilities even on the confirmed trials. The classifier sees only colour and tag reports. The proof assumes ideal storage, fresh tags and static clock rates throughout the appointments. It does not use clock values as source labels.

N=2 is the first separation giving a finite upper bound on the rate ratio. With the routed detector this costs at least 6+10 slots per copy under the same accounting. The 850-copy comparison uses 13,600 slots if every detector result counts. Requiring confirmed exchanges on both links at both appointments reduces the informative probability per launch by 81. The [integer test](test_short_risk.py) replaces 2/243 by 2/(243·81). To reach the same average error against uniform now takes **68,909 launches** at a fixed budget. Requiring confirmation on just one link twice takes 7,656. For opposite signs these two counts are 25,379 and 2,819.

A design using fewer copies requires a supplied controller that learns both links’ replies in time to schedule the next visit. Repeat the memory operation at each B until both links have confirmed at least once, possibly at different visits. Start a second block N sweeps after the last B of the first. Each link has two confirmed events separated by at least N sweeps. Stop decisions use only independent tag reports. A block has expected length 2/(1/3)−1/(1−(2/3)²)=21/5 sweeps, the expectation of the longer of two independent geometric waits. Completing the last A costs a total of N+37/5 sweeps on average for both blocks and the gap. At N=2 the same 850 copies now cost **24,480 expected slots** including the detector, with no fixed deadline and before preparation and reset. The count excludes controller latency. If the links cannot coordinate within a sweep, preselect r visits per block and compare their logs later. The success probability is then [1−(2/3)ʳ]⁴ and the total is N+2r−1 sweeps before the detector. None of these procedures establishes that the measured rates are gravitational.

## 2b · Why the short slice matters

[Observer 0's 13,952 elapsed primary intervals](../slice202/window.md) contain no verified series of fresh guide preparations. Even if one count or pulse slot were charged one such interval, the routed 850-copy design would cost at least 8,500 serial slots and the central 2,552-copy design 10,208 before preparation and readout. Neither fits serially inside the 2,781 intervals bracketed by all seven observers. Parallel copies require a demonstrated common preparation and independence. Other observers learning the same initial reading do not supply fresh trials. These are resource comparisons only. The Level 4 guide is a separate experiment with a supplied release.

The frequency identifies the prepared source change through the stated family. It would still separate the arms if no physical volume responded. The link to proper area, the gravitational stress and the common geometry for free motion and light therefore remains open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.short_sort"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_short_sort" "$m.test_short_risk"
~~~
