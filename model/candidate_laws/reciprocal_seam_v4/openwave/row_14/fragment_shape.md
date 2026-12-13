# Does the negative centre survive removal of the price filter?

**The price minimum forces a negative centre on each of the two separated quartets. Releasing the same ten and measuring every outcome gives the opposite mean sign at every nontrivial range from sweep nine through sweep sixteen.** The result covers all complex superpositions of the six launch columns. It also holds when requiring just the two central vacancies from sweep ten onwards. Those comparisons concern the entire neutral release. The separate tests below ask how much of that signal can still be attributed to a neutral nine.

[Calculation](fragment_shape.py) · [Readings](fragment_shape.json) · [Independent detector and checked inequalities](test_fragment_shape.py) · [Breakup test](../row_13/escape.md) · [Earlier two cameras](shape.md)

## Agreement on the detector

Use the same [signed ten](../../research/common_source/README.md) in the middle ten positions of the twelve-holder guide. The two ends are 1557806156 and 1557806862. The gap G means that **1557804864 and 1557804352** both report vacancies. The receipt lists every holder and the four matchings. Each observer counts continuing records from release, including waits. A sweep takes four matched counts. The trials are isolated follow-ups on the route of release `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Only the addresses and schedule inputs come from that acquisition.

Keep the 48-term colour sign and the 27 signed placements of weak members. The first three input columns put the minority upper in triple A, B or C with an upper as tenth member (N). The next three interchange the weak labels (P). The total includes six colours, two uppers and two lowers in every case. Use registered release on this path with the exterior fixed and faces parked. Read once at a chosen stop on fresh copies. No in-flight observations or additional contacts enter the calculation.

Each observer reports occupancy and signed outward charge from the adjoining electric readings. Let C denote a colour with charge +1/3, L a lower with −1 and U an upper with zero, in units of e. The eight nonzero replies form S. For each range r, report the mean charge within r enrolled links of a uniformly drawn member j of S, averaging over all choices in the terminal record.

    Cᵣ = (1/8) Σ_{j in S} Σ_i qᵢ 1[|i−j| ≤ r].

The individual sum is the difference of the two boundary readings. The independent test checks that equality on every one of the 83,160 sharp words. This uses a detector range along the enrolled path. It assumes no conversion to metres. At zero and eleven the reading vanishes. The complementary charge is always its negative. A uniform neutral response gives zero. Holding positions and the gap fixed and permuting the six C and two L uniformly also gives zero since each position then has mean charge zero. This remains true on requiring the last occupied site to read U. A price filter does not preserve that symmetry.

## Remove filters one at a time

First consider a different distance, the rank among charged reports. Take the first and last four charges in path order. Require each group to be neutral. On a failure score zero in the full ensemble. On success take the mean of the two within-group readings, each using its own four charged origins and distance in charged ranks.

In a neutral quartet r = 1 and 2 both give +1/6 when L is at an end and −1/6 when it is internal. Range three always gives zero. With G and the minimum squared cut sum of 12, each side has a U and one of CLCC or CCLC after ignoring U. All sixteen allowed words therefore give −1/6 even before any colour test. This sign follows from the selection. The [free release](../row_13/escape.md) supplies the probability to see it.

The following are extrema over the six-dimensional source at **count 20**. Each row retains all launches, with zero contribution for any failed condition.

| Additional condition on neutral quartets | Minimum | Maximum |
|---|---:|---:|
| None | .003365 | .037234 |
| G | .000156 | .005451 |
| G and exactly one quartet plus U on each side | −.000044 | .003444 |
| Same, excluding the price minimum | .000071 | .003548 |

G alone need not put a full quartet on each side. Keeping exactly one quartet per side, the sum of the last row and −Pr(minimum and G)/6 gives the previous row for each launch individually. The minima need not occur for the same launch. At counts 52 and 64 the one-quartet-per-side mean is positive even with the floor included. Requiring just balanced charged ranks gives a positive contribution at every complete sweep tested from 12 through 64 counts.

## Count all charges at their actual detector separations

Return to Cᵣ on all eight charged origins with no group assignment. On G-only trials give misses zero, with no quartet, electric price or colour condition. For the leading neutral nine use a separate rule. If the last occupied holder reports U, omit that U and use each of the remaining nine reports as origin with weight 1/9. Otherwise score zero. This measures a terminal assignment. It cannot identify the original partner. The largest possible distance on the nine is ten.

| Comparison | Matched counts tested with positive means at every nontrivial range | Minimum at 52 | Minimum at 64 |
|---|---|---:|---:|
| Full release, ranges 1 to 10 | 36 to 64 every four | .005190 | .005183 |
| G only, ranges 1 to 10 | 40 to 64 every four | .000063 | .000035 |
| Leading neutral nine, ranges 1 to 9 | 32 to 64 every four | .001244 | .001163 |

These are minima over both ranges and launch amplitudes. At count 20 the summed full reading still spans −.04536 to +1.01248. The later windows were found by inspecting the simulation. No inference about intervening matching counts or indefinite persistence follows. By expanding a nonincreasing range weight into its nonnegative successive drops, every filter with a strict drop across one of the indicated ranges has positive mean at the stated stops.

At 64 the last occupied holder reads U on 18.50% to 21.20% of all trials. The summed eight-origin contributions when the last occupied holder is U, C or L span [.04925,.14035], [−.20138,.00641] and [.23730,.93168] respectively. The large positive signal can therefore include a negative compensator. The separate neutral-nine test gives [.04372,.13170] on the same all-launch convention.

## Can the nine survive a change of companion?

On every terminal record omit either U. Use the other U together with the eight charged origins. The signed source itself is unchanged, and no trial can fail. A fair coin gives a positive mean at **every range 1 through 10 for every coherent launch at each complete sweep from count 40 through 64**. The minimum across launch and range exceeds .0048 e at both 52 and 64.

Allow a detector that favours either assignment by up to two to one on each record, even using the charge readings to make that choice. Let Lᵣ and Hᵣ be the smaller and larger responses to the two possible omissions for that record. The mean cannot fall below the expectation of (2Lᵣ+Hᵣ)/3. At counts 52 and 64 the resulting lower bound exceeds **.00050 e at every range** for all six-column inputs. For each tested sweep from count 44 through 64 even the looser combination of the two separate minima exceeds .00023 e.

For unrestricted assignment, sum the responses over all ten ranges before taking the smaller answer per record. This gives the worst signed first moment M for that choice of nine. M equals minus the charge-weighted mean distance to the origins. Positive M means positive charge lies closer to these origins on average. It need not mean every range has a positive response.

| Launch restriction | Least M at 52 | Least M at 64 |
|---|---:|---:|
| Arbitrary complex six-column launch | −.043736 | −.046393 |
| N, sum of three amplitudes zero | .015916 | .002254 |
| P, sum of three amplitudes zero | .184110 | .170307 |

The zero-sum condition covers [all three strict partner assignments](../../research/common_source/README.md) within either class and their coherent combinations. The separate bounds extend to mixtures of these classes. Coherence between N and P is outside this last inference. The P test also reads a neutral nine at the end. It does not establish that a positive nine stayed intact.

A concrete failure outside the restriction is N with its minority in the third triple at count 64. Choosing the U that gives the smaller moment yields −.014345 while the other choice gives +.587094, with the same releases. The observer must specify how a companion is assigned. The law has yet to select that assignment or identify a persistent neutron and proton. No comparison of their masses follows.

## Precision and checks

On each stop each score gives a Hermitian form A on the six inputs. The receipt reports its least and greatest eigenvalues. At counts 52 and 64 and for selected comparisons at 20 it also supplies the predicted means on 36 normalized launches, in units of 10⁻¹⁰. Read each basis vector, then every lexicographically ordered pair combined with relative phase 1 or i and equal weight. Subtract half the sum of their basis means from the two pair means to obtain the real part and the negative imaginary part of the corresponding entry.

The test checks positive leading principal minors of the reconstructed form minus each proposed lower bound times the identity, using integer arithmetic on the rounded means. For a zero-sum restriction it first pulls that difference back along the columns (1,−1,0) and (0,1,−1) in the designated class. The checks concern the supplied means. These are numerical predictions from simulation, with no claim of experimental accuracy or certified propagation roundoff.

If every one of the 36 means for a detector differs from the supplied value by at most ε, a diagonal changes by at most ε and each off-diagonal by at most 2√2 ε. The operator error is below 16ε by the maximum absolute row sum. The same bound applies to the normalized two-to-one mixture. Thus ε = .00002 e would resolve its .00050 e margin. For the gap-only reading at 52 and 64 the checked .000030 e margin would need tighter control, for example ε = .000001 e. Charge permutations give an exact null for the fair choice independent of sign. For a detector using signs to choose the omitted U, randomization must repeat that choice procedure.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.fragment_shape"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_fragment_shape"
~~~

Use `--mounted` in the first command for the external route check.
