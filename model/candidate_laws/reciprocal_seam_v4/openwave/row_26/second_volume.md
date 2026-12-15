# What the second sweep reveals about a missing neutral

**Three pair counts can keep exactly the same joint distribution while the correlations between the six homes change.** In group 4077605815 the counts miss every single removal. Retaining which end of each pair reported the lower distinguishes all three. For OW-26 this rules out using the three count entropies alone to infer the volume of those comparisons.

[Catalogue results](second_volume.json) · [Calculation](second_volume.py) · [Independent path sums](test_second_volume.py)

## 2a · Keep the six reports together

Use the [first-sweep registrations](tree_volume.md) on all 115,986 closed trees of three strict pairs, Level 202 radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the starting letters and contact order. On fresh copies hold the exterior fixed and supply the same field panel f = 0 or −1. Compare intact launches with replacing each of the three neutral uppers in turn by a vacancy. Keep the lower placements and electric readings. Each participant counts continuing records including waits. Run the ordered visits twice **without an intermediate reading**. The second sweep can recombine paths separated by the first.

On every attempt each home reports its lower indicator L, either 0 or 1. For each original ordered pair (a,b) retain both the count Lₐ+Lᵦ and the signed difference z = Lₐ−Lᵦ. Average the three marginal Shannon entropies of the counts in nats. Separately form Gᵢⱼ = mean(zᵢ zⱼ) from simultaneous reports and V = √det G. The diagonal gives the frequency of one lower per pair. The off-diagonals retain orientation information lost by counting. [Counting all stocks](stock_volume.md) uses a different detector that can resolve some changes on the first visit.

The calculation uses the [uniform coherent vacancy](neutral_control.md) to represent the intact charge readings. The independent check propagates the actual intact stocks and each sharp substitution, summing amplitudes by word and electric readings on two paths and a fork. All four preparations reproduce the first-sweep charge control.

## Changes at the end of sweep two

The 1,040 ordered patterns are weighted by their catalogue frequencies. Each panel has 347,958 removal comparisons. Changes are removed minus intact. Up and down require magnitude strictly above .001 in the indicated quantity. The bands summarize calculated probabilities and carry no sampling confidence.

| Comparisons | f = 0 | f = −1 |
|---|---:|---:|
| Mean entropy up / down / within band | 277,478 / 59,667 / 10,813 | 297,138 / 42,822 / 7,998 |
| V up / down / within band | 124,922 / 217,340 / 5,696 | 125,078 / 215,803 / 7,077 |
| Both up | 85,709 | 92,131 |
| Entropy up, V down | 187,335 | 199,004 |
| Entropy down, V up | 33,201 | 27,514 |
| Both down | 25,372 | 14,331 |
| At least one within band | 16,341 | 14,978 |

Changing the field reverses the sign of the V change on **48,946** removals with both changes outside the band. The two panels use the same groups.

## How the counts miss a change

In [4077605815](https://ldc.floatingpragma.ai/v4/?replay=collective&group=4077605815), canonical homes 0…5 are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945 and 1359203430. The letters DADDAA place uppers at 0, 2 and 3. Orient each difference from the first listed home to the second in pairs **01, 24, 35**. The visits are (02,45), (01,24,35), repeated. In those orientations the starting fields are (f,f) and (−f,−f,−f).

1. The first visit meets equal charges. The second leaves one lower in each strict pair.
2. At visit three, 1 and 3 are untouched. Their reports fix the preceding lower indicators at 0 and 5. The totals on 02 and 45 then fix the preceding indicators at 2 and 4. Every output has a unique earlier lower layout. The transfers depend only on charge and field. The full lower distribution still agrees.
3. Visit four preserves the three strict counts jointly. Within those counts, paths can interfere at the two ends of a pair. At f = 0 the correlation between 01 and 24 is .361515 intact and .324543, .290520 or .313342 after removal at 0, 2 or 3 respectively. Each change is resolvable with absolute error .005 per correlation. The corresponding V readings are .426250 intact and .462079, .441180 or .494942.

**2b · Limit for OW-26.** Keep the terminal words for the [exchange comparison](exchange_meter.md) or the [three-home detector](face_meter.md). A volume defined by charge differences still needs an independent calibration to proper volume. These counts do not establish a fixed-proper-volume entropy response, an area law or curvature.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.second_volume" --group 4077605815
.venv/bin/python -B -m "$m.second_volume"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_second_volume"
~~~
