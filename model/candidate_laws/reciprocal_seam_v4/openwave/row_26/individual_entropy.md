# What does the entropy of an individual strict pair tell us?

**Two isolated launches have identical exchange entropies at every count and different measured energies above their common minimum.** The labelled sign of a third comparison resolves the difference. Both readings leave absolute rest energy undetermined.

[Chart and probabilities](individual_entropy.json) · [Reader](individual_entropy.py) · [Checks](test_individual_entropy.py) · [Catalogue coverage](../rest_reference/energy_index.md)

## 2a · Which population?

Use the [Level 202 records](../slice202/receipts/reports/census.json), radius 13,952, seed 2026120202, shot 0, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The two homes compare the electric write. Observer 0's arrival dates refer to initial reports.

| Give one vote to each | Answers and counts | Shannon bits |
| --- | --- | ---: |
| In-core strict pair, lower offset's write in thirds | −3, 0, +3 with 3,124,617, 6,253,198, 3,123,555 | 1.499798855 |
| Same pairs, former double first | LU, UL with 6,253,198, 6,248,172 | .999999883 |
| Complete single-seam footprint only | LU, UL with 5,236,362, 5,233,020 | .999999926 |

L denotes the lower and U the upper. Zero write leaves L at the former double. A nonzero write puts L at the former vacancy. For example, offsets 1358954498 and 3523215361 report zero, while 1358954518 and 1358954697 report +3 and −3 respectively. These population entropies change with the question. An individual archived answer has a surprisal relative to the selected population.

The [Collider table](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/information.json) has SHA-256 `598fb0bbad3be41ee1ae1facff2b87babd3e952cc1a70a8b2a04e51755505adc`. Its `guard_primary` comparison also includes quiet contacts, giving .135954403 bits overall. We condition on the strict row using [the deposited breakdown](../rest_reference/contact_coverage.json).

## 2a · Repeat the same preparation

For each sharp pair, prepare isolated copies using the two supplied incoming fields f in thirds. On fresh copies measure a change of placement after n continuing visits, without monitoring in between. Separately read the odd sign of the full exchange with its write after one visit. These are [calculated follow-ups](../rest_reference/formation_cost.md), with no assumption that the archive measured repeated trials. Write H(p) for binary entropy in bits.

| f | H(change at 1) | H(change at 2) | H(odd) | Odd rate LU / UL | Excess LU / UL |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .999999737 | .027875855 | .997971284 | .473490 / .526510 | .744836 / .828169 |
| −1 | .999999997 | .004091599 | .999774439 | .491159 / .508841 | .771632 / .799410 |

The excess is the native mean above the two-mode minimum in radians per visit. Put g=π/4, d=(2f+3)/72, w=√(g²+d²), z=d for LU and −d for UL. The centred generator −gX−dZ squares to w²I. Thus

    pₙ = (g sin(nw)/w)²,      O = 1/2 − z p₁/g,       excess = w − z.

For both launches pₙ agrees for every n. The two odd rates sum to one, so even their entropies agree. The excesses differ by 1/12 and 1/36 respectively.

**Whole histories.** The same ambiguity holds with any predetermined sequence of complete two-outcome rank-one projective measurements and unitary intervals on this pair. Orthogonal inputs give complementary first-outcome probabilities. Every later transition matrix is the entrywise squared modulus of a two-dimensional unitary, unchanged when both binary labels flip. With projection onto the detected ray, the joint probabilities therefore match after flipping every answer. Entropy is invariant under this permutation. Adaptive choices and added channels are outside this statement.

**Keep the sign.** With calibrated g, the labelled p₁,p₂ give w=g√((1−p₂/(4p₁))/p₁) and O gives z. The [source intervals](../rest_reference/formation_cost.json) allow absolute error 10⁻⁷ per rate. If storing information scores, a signed distinction survives in the divergence D of the odd distribution from a chosen odd frequency 1/3. In bits,

    O = H(O) + D(Bernoulli(O) ‖ Bernoulli(1/3)) − log₂(3/2).

The asymmetric reference re-encodes the labelled frequency. A fair reference loses this distinction. Neither procedure fixes a common additive energy or identifies a fixed-volume regional entropy and its source. [Gravitational weighing](relative_weight.md) requires those independent comparisons on the same excitation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.individual_entropy"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_individual_entropy"
~~~

To verify the Collider copy too, append `--catalogue ../large-defect-collider/docs/LSS/data/reciprocal_seam_v4/information.json` to the reader command.
