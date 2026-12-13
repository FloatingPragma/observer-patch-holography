# How far can ordinary occupation reports go?

**The three-block preparation can be tested directly.** In the [24-holder comparison](split.md), exactly one upper per eight-site block has probability .10729627 for the truncated low triple and one for every combination of the specified split products. The split inputs impose that occupancy constraint. It survives interference among them.

[Exact probabilities](occupancy.json) · [Calculation](occupancy.py) · [Independent checks](occupancy_test.py) · [Phase and sign detectors](guide_alias.md)

## What the holders record

Use the 24 holders at aligned indices 1022 through 1045 on the [deposited route](guide.json), release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Number them 0 through 23 locally. On a fresh copy read at release after alignment. The supplied inverse and terminal alignments cancel at this stop. The detector distinguishes an upper from a vacancy by load. Both are electrically neutral. Keep every trial. There is no need to interfere a full exchange with an idle arm for these particular comparisons.

| Report | Truncated low triple | One upper in each fixed block |
|---|---:|---:|
| Exactly one upper in the first eight | .28750944 | 1 |
| Exactly one per block | .10729627 | 1 |
| Both first holders occupied | .01224623 | 0 |

Even the first eight reports suffice for a strong contrast. A threshold of .64 on the first probability tolerates absolute error .35 at these exact preparations. The last comparison uses only holders **1375516542 and 1375516543**. Within the broader class of arbitrary one-upper profiles in each block and their mixtures, one binary site report can have any probability. Two holders are minimal in that class when counting the number of distinct sites read, given repeated copies and exact preparation.

## Move the block boundaries

Take three disjoint, ordered intervals on the same path. Put one upper in each, with arbitrary amplitudes. Allow arbitrary mixtures and normalized coherent sums over different placements and different widths. Every joint occupancy word in their support must be possible for at least one placement. This follows by expanding in the common ordered position basis. Destructive interference can only remove words from the union.

Write i < j < k for the three occupied positions. If the middle interval has at least h sites, its entire length must fit strictly between i and k. Thus the event **k−i ≤ h** has probability zero. This remains true under arbitrary translations, even if the outer intervals extend beyond the aperture. The event requires seeing three uppers within the 24 holders. Count any trial with fewer as a miss. If h = 2 this simply asks if three consecutive holders all report upper.

Requiring all three intervals to fit within the aperture gives a stronger test. Suppose every width is at least h. Any gaps between intervals can be assigned to adjacent blocks. A partition has cuts a,b and occupies [0,a), [a,b), [b,24). The earliest viable cuts are

    a = max(h, i+1),    b = max(a+h, j+1).

An assignment exists exactly when a ≤ j and b ≤ min(k,24−h). Indeed any later choice of a can only increase the required b. The last column below counts every impossible word for this full class. Both columns give probabilities for the truncated low triple. Each event has probability zero for its corresponding class.

| Minimum width h | k−i ≤ h | Excluded by every partition inside the aperture |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | .04538592 | .06923863 |
| 4 | .21475752 | .33385837 |
| 8 | .58428790 | .89270373 |

The last column is the strongest support exclusion for these partitions with arbitrary profiles. Each feasible word can itself be prepared by concentrating each profile at one site. For width one the union covers all 2,024 words. Their coherent span contains the full three-upper sector. Even starting with plane waves, if arbitrary disjoint singletons with gaps are permitted, restricting nonvanishing waves to those sites and normalizing yields the three sharp factors. This last construction loses the aperture needed to measure their original phase ratios.

## What the test establishes

The comparison detects a property of the supplied spatial support at release. It cannot certify a frequency, an exchange sign or persistence. The two-sweep light cone protecting [three selected arrival ratios](guide_alias.md#why-two-more-holders-matter) does not protect every occupation word in the aperture. The [conserved sign test](threshold.md) uses a different packet and constrains independent fragments without the three-block restriction.

The calculation groups the exact integer weights of [the same low mode](split.py) in the basis 1, √6, i, i√6. A ratio of event and total weights is fractional linear in √6, with positive denominator. The two rational endpoints enclosing √6 therefore give outward bounds. Each saved probability interval has width at most 10⁻¹⁴. The independent check rebuilds the probabilities from the vacancy factors by interval arithmetic and enumerates all cuts for every minimum width.

From the research repository run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
.venv/bin/python -B -W error -m "$m.occupancy"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.occupancy_test"
~~~
