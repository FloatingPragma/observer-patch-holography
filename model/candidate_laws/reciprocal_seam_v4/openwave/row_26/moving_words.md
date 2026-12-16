# Four new exterior answers, with the wrong sign for compensation

**2a · Keep the same trial.** Use the same [moving and uniform launches](moving_ceiling.md) on the three registered guides. After B at continuing count 1, record the two exterior exchange signs on 12 and 56 by their joint projectors. Keep all four words. Let A and B act untouched. At count 3 measure the following five-way exterior comparison.

* Report odd on 16 with 25 equal to 00 or 44, distinguishing these cases.
* Report odd on 25 with 16 equal to 00 or 44, again separately.
* Otherwise report rest.

These are orthogonal projections. They require a **supplied joint analyser** on the exterior. Pairs 16 and 25 are not enrolled links. No extra turn or interior measurement occurs in the main run.

The old word probabilities are (.5,.2,.2,.1) in lexicographic odd-bit order on either launch. For the double odd word the joint probabilities of the five extensions are

    moving       (0,0,0,0,32)/320
    uniform      (1,1,2,2,26)/320.

Each other word admits all five answers on both launches. [Complete table](moving_words.json) · [Calculation](moving_words.py) · [Independent branch check](test_moving_words.py). Combining the first two and the next two outcomes gives the minimum three bins for three possible extensions, with two newly possible. Absolute errors below 1/640 per joint rate distinguish even the individual changes. Exact absence follows from the preparation, beyond what finitely many misses establish.

**1 · Why the four zeros occur.** After the two odd results, 12 and 56 are each in the antisymmetric combination of 04 and 40. The moving preparation leaves 34 in the plus combination, whereas the uniform one gives equal weights on plus and minus. A only adds phases. The plus branch is invariant under reflection of the entire guide, which commutes with B. Its 34 letters after B cannot carry odd reflection when the four exterior letters contain one or three uppers, since then 34 are identical. This excludes all four reports. The minus branch gives conditional probabilities (1,1,2,2,10)/16 by the two exchange turns. As a control, sharply reading letter 3 after the old word and ignoring its result makes this branch comparison identical on the two preparations by removing the central coherence.

**2b · Support versus weights.** If completions mean positive-probability extensions, the mean log count increases by (ln 5)/10 as full entropy increases by 1.4 ln 2. A compensating exterior contribution would have to decrease. In fact any fixed finite protocol has a positive effect E per transcript on the twenty-word space. A positive moving rate implies E is nonzero there, hence tr(E)/20 is positive too. Whenever the old word weights are matched, no such refinement can reduce the mean log count going to uniform. For two full-support launches the supports agree exactly. This covers adaptive protocols fixed across launches, even on a fixed finite number of fresh copies. It does not fix changing old weights, changed apparatus or an independently defined geometric capacity. For completions defined by apparatus possibilities alone, the list stays fixed throughout.
