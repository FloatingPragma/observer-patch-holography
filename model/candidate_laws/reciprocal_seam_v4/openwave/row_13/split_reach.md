# Which earlier splits can two terminal reports rule out?

**Two middle holders can rule out a neutral division at the middle cut at every completed count of the last sweep.** The confirming report occurs on more than 63% of every tested N or P preparation at count 52 or 64. A second test at the right end reaches back three sweeps, with a lower success rate. Both include neutral fragments of arbitrary electric price, internal order and relative phase.

[Frequencies](split_reach.json) · [Calculation](split_reach.py) · [Support and integer checks](test_split_reach.py) · [Earlier minimum-price comparison](../row_14/last_pair.md)

## What the holders compare

Use the [six signed launches](escape.md#one-launch-and-one-release) on the same twelve holders, with both vacancies and the companion moving, zero exterior, all electric writes and parked faces. Release 20261203-electric-seams-v1, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the path and priorities. These are simulated follow-ups. Each holder counts continuing records from release including waits. On fresh trials stop at T = 52 or 64. Make no intervening measurement.

Number holders 0…11. A colour C, lower L, upper U and vacancy 0 give charges +1, −3, 0 and 0 in thirds. Fⱼ is the outward electric report after holder j. The zero exterior gives Fⱼ = Σᵢ≤ⱼ qᵢ. At F₅ = 0 each six-holder half must contain three C and one L. The remaining seats can be any allowed upper or vacancy. No gap, minimum price or identity of the colours is needed for this division.

| Terminal yes, per original attempt | T = 52 | T = 64 | Excluded at every indicated count, inclusive |
| --- | ---: | ---: | --- |
| Middle cuts | >.6317 | >.6532 | F₅ = 0 at any count T−4…T |
| Two lowers on the right end | >.0070 | >.0093 | One lower in each half at any count T−12…T |
| Two lowers or two positives with an even exchange | >.0692 | >.0850 | Neutral halves with an alternating colour triple on the right at any count T−12…T |

The rates cover every coherent combination or mixture of all six columns, including mixtures across the two terminal ages with their own windows. The exclusion itself applies to any input on this inventory. It includes entanglement between halves. The last row requires the three right colours to be in their alternating subspace, as in the two-determinant test. A measurement copying those names can spoil this condition.

### One sweep, no colour analyser

Holders 5 and 6 (1557804864 and 1557804352) compare their **outside** cuts in path orientation. Answer yes if

    F₄ ∉ {−1, 0, 3}    or    F₆ ∉ {1, 0, −3}.

Only the last visit of a sweep changes F₅. If F₅ is zero at any count from T−4 through T−1, just before that visit F₄ = −q₅ and F₆ = q₆. The final exchange changes neither outside cut. A final F₅ of zero also implies both allowed readings. Thus yes excludes even one such neutral division. A split with both central seats vacant is also excluded at T−5 since the intervening bridge fixes two vacancies.

### Three sweeps, one end

Holders 10 and 11 (1557806850 and 1557806862) can simply report two lowers. For the stronger determinant test also accept two positives whose exchange sign is even. Preserve both colour orders and measure (I+S)/2 with the calibrated full exchange S. On two positives the ranks are five and six. Count every other answer as a miss.

Trace the last pair backwards through the registered contacts. Its left edge expands from 10 to 9, 8, 7, 6, 5 on undoing the visits at T−2, T−3, T−6, T−9, T−12 respectively. A checkpoint at T−12 is **after** the last of these forward visits. Only holders 6…11 can supply labels to the final pair from that checkpoint onward. Each gate acts on two labels and its own electric reading. A waiting phase cannot carry another colour or lower across a cut.

Within this region one lower cannot supply two. On a right determinant any two positives are odd under exchange. Along every allowed routing an exchange of two of its colours acts by a sign. The other gates transport their names without distinguishing them. Thus the even component is zero on every routing and on their coherent sum. From T−6 through T the argument excludes a split into **three positives and one lower per side** at any cut. The last four holders are then the only possible suppliers and belong to the right fragment. Away from the middle, zero flux alone allows a side containing only vacancies or uppers. For instance two vacancies on the far left permit both lowers on the far right at the terminal count. For the even test retain the right determinant hypothesis.

## What an earlier measurement would show

For either test write E for the terminal yes projector, V(T,t) for the following unobserved visits and Pₜ for a split projector covered at checkpoint t. The support proof gives the operator identity

    E V(T,t) Pₜ = 0.

Consequently E kills the whole span of all such split outputs at all covered times. Insert an ideal binary split measurement at any subset of the stated checkpoints, preserving coherence within each answer. Any branch recording a split has zero terminal success. To see this, remove later negative projectors one at a time from the terminal end using E V(T,t)(I−Pₜ) = E V(T,t). The last positive projector then gives zero. Removing all negative projectors the same way shows that the all-negative branch has **exactly the original success amplitude**. These identities extend to mixed inputs and an untouched reference by linearity.

Thus actually recording these questions would give no split at any asked count on every successful trial, with unchanged joint yield. The probability of an entirely negative run is at least the listed rate. Without those intermediate records this is a prediction for that specified intervention. It assigns no path to an unmeasured constituent. Finer intervening questions, earlier breakup followed by reassembly, other partitions and fractional counts are outside the respective guarantees.

## Controls, recovery and limits

One count earlier suffices to lose each middle-division exclusion. Supply neutral determinants `CCLC00 LCCCUU` at 47. The middle test at 52 passes with probability .374675. Supply `CCCU0L UCCC0L` at 39 and the two lowers can reach the right end at 52 with probability .006293. These are separate preparations. A neutral division here need not be two fragments far apart.

The [36 frequencies per test](escape.md#how-36-binary-frequencies-suffice) reconstruct the success effect on the six inputs. Integer leading minors certify floors (.631780, .007050, .069260) at 52 and (.653250, .009370, .085100) at 64 on the rounded banks. Error of 10⁻⁶ per mean, including calibration and rounding, costs less than .000016 in operator norm. This leaves the displayed bounds. It is a required precision, with no interval enclosure of the simulation. Exact exclusion assumes the stated gates and ideal tests.

At a known age, a stronger supplied analyser could retain the whole successful output coherently, including all writes, with only a yes flag. For the map X from six inputs to that output the same lower bound c gives X†X ≥ cI. The calibrated contraction √c (X†X)⁻¹X† could then return any six-column input with probability c. The two local reports alone do not perform that recovery. The successful reports concern finite reach and a particular split. They establish neither uninterrupted attractive binding nor a conserved energy threshold, particle identity or mass ordering.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.split_reach"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_reach"
~~~
