# The third visit recovers the launch stress from ordinary diary entries

**Two preparations give the same total entropy rate, 1.5 bits per visit. The positions contributing those bits separate them.** For a stationary release this predicts the energy and pressure readings on unmonitored copies. It needs neither a final colour census nor any change to the contacts.

[Diary](diary.md) · [Decoder](diary_pairs.py) · [Rates](diary_pairs.json) · [Native replay and controls](test_diary_pairs.py) · [Independent stress comparison](stationary_pair.md)

## 2a · Keep the side of the answer

Use the Level 4 diary on 291–290–481–483–480, numbered 0 through 4. The receipt pins the chart and preparations. A serves 01 and 23, B serves 12 and 34. Pick one of four agreed bases uniformly on each supplied copy and retain it for the whole trial. Keep the waiting colour and both leaders' reports on every visit. After a turn the leader's original colour appears on **both**, **the other holder alone** or **the leader alone**. The last two answers give a fair side bit on unequal colours. The first gives zero side entropy.

Index positions at launch. Maintain a distribution of assignments of these indices to current positions. Begin with the identity. At each recorded mismatch follow the reported exchange or stay. At each equality split the weight equally between the two assignments. This uses only the answers already in the record. It makes no claim about the identity of indistinguishable colours.

At a visit, use the weights **before** updating. Credit each reported answer to each possible original pair in proportion to its weight. For pair ij, write the three mean credits per trial as a, b, c in the order above. They sum to its meeting probability m. The two contacts together always contribute two units of weight. No trials are discarded. The side entropy in bits credited to ij is b+c. If p is its launch odd probability, then

    b+c = m(1+p)/2,        p = (b+c−a)/m.

**Why the split works.** For proof only, condition on an initial basis word. The [complete diary](diary.md) has the classical word probabilities even for coherent preparations. For each fixed sequence of replies, different possible input words have distinct surviving output words. The native test checks this one-visit injection on every column, so it composes. On an unequal contact the two sides have equal probability for every word. This holds after any earlier entries and given the leaders, waiting colour and both equality flags at the current visit. The two side bits, when present, are independent.

One can implement the split by independent fair coins on equalities, then average the coins out. Condition on this external seed when computing the diary entropy. Given any original word, after averaging the seed the two assignment moves per visit are independent fair transpositions, with a law independent of the word. Consequently meeting ij does not bias whether its original colours agreed. The [four bases](contact_words.md) give mean disagreement (1+p)/2. The seed contributes **no** measured entropy. The test checks the meeting and both side frequencies separately for all 243 words, including an all-equal word with no side bits. Always choosing stay on equality fails. On uniform colours that convention falsely infers p = 0 for pair 12 instead of 1/3.

## A finite reading with a late-time check

In lexicographic pair order 01,02,03,04,12,13,14,23,24,34 the meeting probabilities at visit three are

    (8,3,3,2,3,3,2,4,2,2) / 16.

This is the first visit with all ten present. Every later probability is at least 1/8. The transition on pair positions averages four permutations, so it preserves lower bounds. Visits three and four have minimum 1/8, and adding two earlier visits applies the same two stochastic matrices to either vector. With known m, an absolute error ε per mean credit costs at most 3ε/m in p, in particular 6ε for 01 and 12ε for 23. Allow separately for imperfect bases or turns.

In long diaries the two-step transition tends to uniform since it is doubly stochastic with a strictly positive fifth power. Each pair then contributes (1+p)/10 bits per visit. This accounts for the entire limiting rate. Conditional on the launch word the only new entropy is the fair side bits. Without that word the additional information over the whole history is bounded by log₂ 243. Thus the total rate gives only 1 plus the mean odd probability. The rates are ensemble predictions. Sampling more visits on a single preparation cannot by itself supply the distribution of launch words.

## Hold out the undisturbed guide

Recover o and i from 01 and 23 alone. The [stationary theorem](stationary_pair.md) then predicts all eight sign means, zero mean flux, site energies (2o,2o+i,o+2i,2o+i,2o) and mean pressure o everywhere. The test compares these predictions with separate measurements on copies without preceding diary reads.

| Launch | Side bits at 01, visit three | At 23 | o | i |
|---|---:|---:|---:|---:|
| Coherent ψ | 1/3 | 5/24 | 1/3 | 2/3 |
| Relative phase erased | 3/8 | 3/16 | 1/2 | 1/2 |

The [diary control](diary.md) and uniform blank agree on all ten credits despite differing on other history statistics. The receipt divides packed entries by 10¹⁰.

**Stationarity matters.** Put U = swap 01 and V = swap 12. The preparations (I ± i[U,V]/2)/243 are positive since the commutator norm is at most two. The real skew commutator has zero diagonal in every common basis, since both swaps keep their permutation matrices. All these diaries have exactly the uniform blank distribution at every length. Yet on copies without the earlier reads the inner odd rate at the first B is 4/9 versus 2/9. The native test verifies both rates and the failure of sweep stationarity. The decoder cannot certify stationarity by itself.

**2b · Limit.** The allocation extracts the contact stress diagnostic from an ensemble of observer records. It supplies no conversion to proper durations, spatial volume or physical stress. In particular the ten contributions cannot replace a joint regional entropy by a freely chosen reweighting.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.diary_pairs"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_diary_pairs"
~~~
