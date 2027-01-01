# Can two unchanged local readings hide a change in the pair?

**2a and 2b · Bounded Level 202, seed 1486.** In the [period experiment](README.md), 19 and 40 can each see the same distribution of period sequences under two choices of grant weights, yet see a difference on pooling them. Now let each keep every issue, receipt and carried count up to a local stop. **At a fixed opening and priority, the two individual distributions then determine the joint distribution.** This holds for any weights on the 64 command sequences and any fixed pair of deterministic local stopping rules.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-journals) · [Signed books](pairs.json.gz) · [Exact test](journal_pairs.py) · [Control on another preparation](../twins/exchange/PAIRED.md)

## What the observers compare

Keep one of the four openings and one receipt priority. Each sponsor counts its own entries from one. With 19 and 40 registered, each receipt includes the latest receipt count known from the other sponsor. The [reader](../echo.py) reconstructs these marks from matched payments. Include a distinct end marker. A stop determines how much of an existing book to read. It leaves service unchanged.

In the first opening let the first command be hold, switch 19, switch 40 or switch both. Hold twice more. Temporarily hide the marks. All four books at 19 agree through entry 235, and all four at 40 agree through 224.

| First command | 19 at entry 236 | 40 at entry 225 | Mark on 19's receipt 32 |
|---|---|---|---:|
| Hold | Receipt | Receipt | 30 |
| Switch 19 | Receipt | Issue | 31 |
| Switch 40 | Issue | Issue | 31 |
| Switch both | Issue | Receipt | 31 |

Compare hold or switch 40 with switch 19 or switch both, giving each option in a pair half the weight. Each local book through its indicated entry has the same distribution. The two entries agree in the first preparation and disagree in the second. Restore the marks and 19 alone can already distinguish the distributions at receipt 32.

## Why every local stop is covered

Make a tree for each observer. Each node is an exact prefix and its children are the possible next entries. At a pair of prefixes X and Y, draw one edge between two children if a trial visits both. Keep only one edge per child pair.

* **A cycle gives two preparations.** Take one trial per edge of a simple cycle and give equal weight to alternate edges. Use the remaining edges for the other preparation with the same weights. Each child appears once on each side of the comparison. The two marginal distributions agree through these entries, but pooling the two books distinguishes the preparations perfectly.
* **Without cycles, the marginal distributions suffice.** Prune each tree at the chosen local stops. A missing branch cannot introduce a cycle. From the two marginal distributions we know the probability of reaching each prefix on its own. Compute joint probabilities in increasing order of the sum of prefix lengths. For each child of X, its joint probability with Y is already known, and likewise for X with each child of Y. These are the sums of edge probabilities at the vertices. In a finite graph without cycles, any nonempty component with an edge has a leaf. Its one edge must carry the entire remaining sum there. Subtract that value at its neighbour and repeat. This determines every child pair. Nodes with just one child also satisfy the argument.

For each priority the four openings gave 55, 54, 53 and 54 branching prefixes at 19, and 62, 62, 60 and 63 at 40. **No pair of branches gave a cycle.** Without marks the first two openings admit cycles at entry pairs (236, 225) and (677, 677). On the separate [paired releases](../twins/exchange/PAIRED.md), all 100 main comparisons give four-edge cycles even with marks. The reader checks the latter on digests of the expanded local journals.

Restricting the possible trials to a shared earlier record preserves the exclusion. Conditioning on different information at the two sites is a different test. The cycle construction supplies weights and establishes no physical source of those chances. New interventions, other openings or additional information require their own comparison.

Run `python3 -IBS journal_pairs.py` here. With the simulator dependencies, `python3 -IB journal_pairs.py --native` registers 40 and 19 on copies of all 512 trials. In both service traversals all eight payment books agree with the archives and every native report agrees with the reconstruction.
