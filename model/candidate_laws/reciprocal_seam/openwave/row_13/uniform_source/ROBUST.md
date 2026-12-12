# A seven-point ceiling even when the inventory sometimes fails

The [nine-site detector](README.md) can exclude mixtures of independent fragments without assuming perfect occupancy on every preparation. The test must **keep failed trials in the denominator**. It still needs the calibrated two-pointer instrument, an honest reading of the final labels and the same incoming ensemble for every exchange choice.

## Fix the test before opening the copies

Use the nine addresses, three triples and probe class of the [selected receiver](readings.json). If these were inferred from data, freeze them using separate copies. Within that probe class count a final word as eligible when each triple contains exactly one weak stock, the six colours have two of each label, and the three weak stocks have the specified minority and majority counts 1 and 2. Keep only eligible words in the sums X and Y. Use their original joint probabilities, with **no** division by the fraction eligible. The prepared source always satisfies the inventory. For the tested exchanges a valid final contribution with nonzero interference requires both the word and its exchanged partner to satisfy it.

More precisely, for X use a weak and a colour **in one triple**. For Y use weak stocks of opposite labels **in different triples**. Both exchanges preserve eligibility in either direction. The original measurements on supported pairs have these forms. The restrictions discard terms that were zero on those preparations. All stated lower bounds therefore carry over.

## Bound each independent component

Let $p_x$ be the probability of reading word $x$ on an opening copy. Assume that within a component of the mixture the opening probabilities factor across some fixed proper split of the nine sites. Arbitrary records can accompany the material. Cauchy bounds each directed length for an eligible exchange $x\leftrightarrow y$ by $\sqrt{p_xp_y}$, so the two directions together contribute at most $2\sqrt{p_xp_y}$. Use the same partition to bound every exchange in that component.

* **Exchange inside one part.** Charge the contribution to $p_x+p_y$. Each eligible word has eight possible exchanges. They form a tree on the nine sites, so at most seven lie inside parts. Their total is at most $7P_{\rm eligible}$.
* **Exchange across the split.** Write $x=(a,b)$ and $y=(a',b')$ in the two parts' coordinates. Now use $u=(a,b')$ and $v=(a',b)$. Independence gives $p_xp_y=p_up_v$. Charge the two directions to $p_u+p_v$. Each recombined word differs from the required inventory by one excess label and one missing label. The two exchange sites now both carry the excess label, which can occur at most three times. Given either recombined word, choose two of these sites. Restoring the missing label at either site specifies the **unordered** original pair uniquely. Thus each ineligible word is charged at most three times. This term is at most $3P_{\rm ineligible}$.

The score is at most $7P_{\rm eligible}+3P_{\rm ineligible}\le7$. The triangle inequality extends this to mixtures, including components that use different partitions. The factorization is required within the chosen probe class. Conditioning on an additional joint outcome that creates correlations would invalidate that premise.

The test counts all 7,290 eligible words per probe class, including colour arrangements absent from the actual source. There are 81 distinct eight-edge trees and 255 unordered proper splits. Counting recombinations from each unordered word pair gives 46,656 ineligible words charged once and 3,888 charged three times in either class. The following standalone check needs only Python.

~~~python
from collections import Counter
from itertools import combinations, permutations, product

colours = set(permutations((1, 1, 2, 2, 3, 3)))
for weak in [(4, 5, 5), (5, 4, 4)]:
    valid = set()
    for pos in product(range(3), range(3, 6), range(6, 9)):
        for w, c in product(set(permutations(weak)), colours):
            rest = iter(c)
            valid.add(tuple(w[pos.index(i)] if i in pos else next(rest)
                            for i in range(9)))
    excess = Counter()
    trees = set()
    for x in valid:
        links = set()
        for a, b in combinations(range(9), 2):
            i, j = x[a], x[b]
            if i == j or max(i, j) <= 3:
                continue
            y = list(x)
            y[a], y[b] = j, i
            y = tuple(y)
            if y not in valid:
                continue
            links.add((a, b))
            if x < y:
                for u in (x[:a] + (j,) + x[a+1:], x[:b] + (i,) + x[b+1:]):
                    assert u not in valid
                    excess[u] += 1
        assert len(links) == 8
        trees.add(tuple(sorted(links)))
    assert len(valid) == 7290 and len(trees) == 81
    assert Counter(excess.values()) == {1: 46656, 3: 3888}
    for tree in trees:
        for mask in range(1, 256):
            assert any(((mask >> a) & 1) != ((mask >> b) & 1) for a, b in tree)
~~~

## What a preparation error can cost

The eight-edge argument without a split bounds any incoming score by eight. If a fraction $f$ of copies is replaced by an arbitrary common contaminant and the remaining copies have lower bound $L$, the reverse triangle inequality gives at least $(1-f)L-8f$. Even 3% such contamination leaves the neutral prediction above 7.025 and the positive prediction above 7.11. These are robustness bounds for a mixture. Estimating the score from finite counts still needs simultaneous sampling and calibration errors. No conclusion about the cost of changed charge products follows from the witness alone.
