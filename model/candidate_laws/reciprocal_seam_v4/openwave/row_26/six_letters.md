# One common basis after two visits

**A single six-letter histogram after A then B predicts both steady changes.** Even the complete histograms at launch and after A together cannot predict either change for every member of the [prepared family](six_way.md). At the two-visit stop, combining all six groups of five still misses information present in their joint report.

[Decoder](six_letters.py) · [Exact checks](test_six_letters.py) · [Launch settings](six_readings.md) · [Pair rates only](six_short.md) · [Independent steady measurement](steady_source.md)

## 2a · What to record

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480 indexed 0–5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the equal charges and exterior fixed. Start before A on 12 and 34. B serves 01, 23 and 45. Count continuing local records including waits. Do not measure in between.

Each holder reports its colour in the same fixed basis after the second visit. Join the six reports by trial and release, retaining all outcomes. Build one histogram per arm on fresh copies. The six labels can be compared later. This does not require a message to cross the guide in two visits.

Use the [ordered reference](ordered_reference.md) and changes Σ tπ Xπ/729 with Σ |tπ| ≤ 1/2048, where Xπ is the product of 3 Swap−I on the three pairs of matching π. The reference, family, timing and detectors are supplied. These are calculated probabilities. The measured change on any word is independent of the common basis because the perturbations and turns commute with common colour rotations.

## Recover the forecast

Write D for the integer table with 729 rows and 15 columns. For word w and sweep F = BA,

    D[w,π] = 32 ⟨w| F Xπ F† |w⟩,
    p_test − p_reference = D t / (32 × 729).

Each of the five turns contributes a denominator two to conjugation. The calculation propagates permutation coefficients and retains permutations fixing w. A separate check carries every word backwards through the turns in its own colour sector, giving the same entries.

For every reported word accumulate its fifteen entries of D. Subtract the reference averages from the test averages. Multiplication by 23328 (DᵀD)⁻¹ gives t. This uses the distinction among the complete words. Retaining only same-letter counts loses information.

From the research root, pass two vectors of 729 counts in lexicographic order of the six letters, labelled 0,1,2. Their totals may differ.

~~~python
import numpy as np
from model.candidate_laws.reciprocal_seam_v4.openwave.row_26 import six_letters, six_way

t = six_letters.estimate(test_counts, reference_counts)
o, m, i, Q = np.asarray(six_way.steady(), dtype=float) @ t
~~~

The output predicts changes relative to the reference. Use the weighted end and wall trials as an independent check. No future reports are inputs to the forecast.

## Why two visits are necessary here

The table gives exact ranks of the probability responses. The last column appends the two steady rows o and Q to those same matrices. A rise by two means each slope can vary while all listed probabilities are unchanged. The budget admits sufficiently small multiples of every such direction.

| Available histograms, one basis | Rank | With targets |
|---|---:|---:|
| Launch | 10 | 12 |
| After A | 6 | 8 |
| Launch and after A | 11 | 13 |
| After AB, all five-holder groups separately | 12 | 14 |
| After AB, all six together | 15 | 15 |
| Launch and all triples after AB | 13 | 15 |
| Launch and all quartets after AB | 15 | 15 |

All smaller reports at a given cut follow by summing the corresponding marginals. The restriction on groups concerns their separate histograms. Linking them by trial across groups could recover the joint word. These limits allow arbitrary processing of probabilities from terminal measurements on fresh copies. They leave interventions and mixed-basis settings open.

## Resolution

Each target is a difference of mean scores assigned to individual words. The checks bound the score ranges by .39901 for o and 1.66265 for Q. Total variation errors ε in each arm therefore cost at most twice the respective range times ε. For the three controls at t = 1/2048, ε = 10⁻⁶ suffices for disjoint forecast intervals in the two coordinates. With N independent trials per arm, a single target of range R has probability at most 2 exp(−Nδ²/R²) of sampling error exceeding δ. A short delay can still require many copies.

For example, at the stated perturbation size the nonzero responses exceed .00000241 and .0000103 respectively. Take δ = .0000012 for o and .000005 for Q. The bound with 620 billion independent trials per arm gives less than 5% risk across the six target comparisons by a union bound. This is a conservative sufficient count for pure sampling error, with no claim of necessity or available copies.

The prediction concerns this calibrated source family. The [one-marker control](six_way.md) changes Q while keeping every ordinary-basis word frequency fixed at all ages. Its two-visit determination supplies no conversion to physical stress or proper area.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_six_letters"
~~~
