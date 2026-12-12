# Does the Level 202 catalogue supply the three groups?

**It supplies candidate locations and signed charge records.** In a bounded [901-owner camera](camera/README.md) there are two overlapping ways to make connected groups of nine with the required two strict contacts and six retained colour readings. Both have neutral total on the recorded shot. On new copies with those six colours, the strict outputs predict either zero or one unit, one half each. This is a new test on the existing observer records. It does not import a Level 1 detector score or binding price into Level 202.

A structural check separates these charge patterns from the [exchange signal](README.md). If the six colour positions are fixed in the preparation, at most two of the eight exchanges that carry the signal can contribute. Even independent coherent choices at every position before ordinary repair give an unconditioned score at most two. The commissioned three-group preparation scores above 7.999999. The difference identifies a missing preparation step. The catalogue does not record an exchange experiment of that precision.

[Catalogue](https://ldc.floatingpragma.ai/catalogue.html?board=l202) · [Join and checks](catalogue.py) · [Manifest digests, counts and records](catalogue.json) · [Material columns](source.py)

## What the separate formation records establish

On release 20261203-electric-seams-v1, radius 7,904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac, the two ends of every one of the 4,007,686 strict seams in complete footprints read a lower and an upper weak charge. There are 2,002,180 in one order and 2,005,506 in the other. A connected component of strict seams need not contain all the retained neighbours involved in a candidate. Three repairs at component 79044096602096 give three pairs of weak outputs. They cannot furnish the six colour positions by themselves.

The released [rim census](https://ldc.floatingpragma.ai/LSS/data/excitations/level202-r7904-quark-rims-census.json) counts 278,144 incident faces with both charge-compatible triples, belonging to 272,561 distinct isolated dipoles. Of those faces 145,781 have complete electrode coverage. The selection already tests the charges. A representative at component 79044077650042, face 4077649980, gives the following comparisons.

* Rows 40, 228 and 248 read $(-3,1,1)$ in thirds. Rows 52, 20 and 200 read $(0,1,1)$. One weak pair and four retained stocks supply the two triples.
* On matched replays moving the outer stock from 248 to 251 gives the receiver $+e/3$ and changes the sender's facing reading by one negative third. Withholding and ordinary repair give zero. The [booked exchange and two sweeps](https://ldc.floatingpragma.ai/LSS/data/excitations/level202-r7904-rim-transfer.json) test transfer. The [three-colour comparison](../../row_12/rim_singlet/README.md) is consistent with independent charge-conditioned tips. These are separate preparations.
* Try completing those two named triples with **any** third triple. At fixed external probe, the strict pair still has opposite weak readings. Only one exchange of opposite weak labels can keep this relation. Only the third triple can exchange its weak position with either colour. Thus $S\le3$. Keeping the two individual signs removes the remaining weak exchange and gives $S\le2$. Even regrouping the nine arbitrarily with the four known colour positions fixed gives $S\le4$. The reader enumerates all 126 choices of four positions in both probe classes. The bound concerns preparations retaining those records. Applying it to an unmeasured coherent copy without the same constraints would be erroneous.

The join checks all three nested exposure manifests and the byte hashes of the player's three excitation indices against the [existing authenticated catalogue](../../../particles/defect_weighing/catalogue/README.md). It reads the named rim from the mounted arrays, checks both electric orientations and follows the instrument records. The full counts above come from the published census. The nested acquisitions are not independent samples.

## Why the charge cannot be selected by cancelling the observed inventory

Let $C$ count retained colour singles and $L$ lower singles in a cut. The initial singles contribute $C-3L$ in raw thirds on the deployed meter. This is −4,882, −7,276 and +6,130 for radii 2,582, 3,000 and 7,904. The last cut has $C=40,172,245$ and $L=13,388,705$. Forcing this sample to cancel would infer $L/C$, which varies across the cuts. The cuts have boundaries, other sources and reference charges. They impose no such cancellation. The maximally mixed five-code prediction $(3q-e)/5$ for the mean per initial single vanishes at $q=e/3$ precisely when trace balance holds. Imposing that zero would put back the normalization sought by OW-12. The [port tests](../../row_12/response_selection/lift/README.md) identify distinct current assignments with the same fixed material pulses.

## An upper bound for unassisted preparation on the tested operations

On a matched copy record whether the owner holds a colour. A vacancy and all weak labels including the double give zero for this indicator. Across all 55 repair and 49 withhold outputs of the native two-owner columns each indicator stays at its owner. The 49 whole exchanges transpose the two indicators. A port turn acts within each block. Free field steps never change the indicators. In particular, for a definite pattern of indicators, induction covers any fixed word and any classical choice of such words, including feedback on a sharp pattern. Conditional on the actual classical records, no term with a different assignment of the colour positions can interfere. The six within-group contributions vanish. The other two contribute at most two by the [pointer inequality](../uniform_source/README.md#why-independent-fragments-cannot-score-above-seven).

There is a stronger test for inputs in which the indicators have independent probabilities. Allow coherence, arbitrary conditional weak correlations and spectators. Use one fixed routing, or a mixture chosen independently of the indicators. The unconditioned operations must preserve these probabilities up to a known permutation. This follows for a trace-preserving instrument which takes each indicator block to the corresponding permuted block. Keep **all** outputs, including branches with wrong counts. The proof applies also to a mixture of such experiments by convexity of the pointer lengths.

For group $g$, let $m_g$ be the probability of exactly two colour positions, $P_i$ the probability of just position $i$ being non-colour, $U$ the probability of three colours and $F_{ij}$ the probability that exactly $i,j$ are non-colour. By independence $P_iP_j=UF_{ij}$. Summing the two directions of each exchanged pair, and using Cauchy over all other labels, gives

$$
X_g \le \left(\prod_{h\ne g}m_h\right) 2\sum_{i<j}\sqrt{U F_{ij}}
\le 2(1-m_g)\prod_{h\ne g}m_h .
$$

Indeed $3U\sum F_{ij}\le (U+\sum F_{ij})^2\le(1-m_g)^2$. The two opposite-weak exchanges give $Y\le2\prod_g m_g$. Adding bounds $S$ by twice the probability that **at most one** group fails the two-colour test. Thus $S\le2$. With independent uniformly mixed five-level singles, $m_g=54/125$ and the at-most-eight bound alone gives $S\le8(54/125)^3<0.645$. The native reader checks the indicator action, the complete binary partitions on a grid of 729 triples of probabilities and the upper-score separation on the successful coherent control.

A herald which coherently mixes permutations need not obey the transport hypothesis. An ordinary charge selection may change the probabilities and requires its own conditioning analysis. The earlier [cyclic and alternating comparisons](../uniform_source/README.md) are exactly the kind of coherent operation excluded here. The distinction is between two preparations that the same meter can separate. These results exclude a source of this particular interference signature on the stated operations. Other observable signatures of binding remain possible.

## Replay

Run the two checks below from RER with the mounted observations directory and sibling Collider. The catalogue script uses the three small indices and bounded reads for the named rim. The camera check has its own instructions.

    m=model.candidate_laws.reciprocal_seam.openwave.row_13.contrast_floor
    .venv/bin/python -B -m "$m.source"
    .venv/bin/python -B -m "$m.catalogue" --archive "$ARCHIVE"
