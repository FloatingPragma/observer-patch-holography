# Can a patch align its records using the questions alone?

**On 64 new starts the smaller reader aligned all 128 windows at the two patches.** It predicted the withheld sign in each. The larger reader aligned 126 windows and predicted three further pairs in each. Two windows had too few definite matches. With offsets ignored the larger reader got only two windows right.

This is a test of [Janus Echo](README.md), an experimental change to the reference Janus law. The final law remains open. These offsets are measured in local entries. The experiment gives no calibration of proper time.

[Plan and amendments](MATCH_PLAN.md) · [Reader](match.py) · [Results](match.json) · [Tests](test_match.py) · [Field phase](CLOCK.md)

## 2b · Match questions before looking at signs

On the settled 80-home sphere take the two disjoint patches around 0 and 58. Give each member six successive words starting at a hidden entry. On start number $i$ counting from zero the base entries are $1+(i\bmod 5)$ and $1+(\lfloor i/5\rfloor\bmod 5)$ respectively. Each member starts at its base or one entry later according to a separate seeded bit. Shuffle the members. Supply the patch membership, grouping of incoming records into streams and the masks of the phase reader.

Keep only the first three ordered triples of requests made here and the same three entries of each incoming stream. Remove contact names, first deliveries, signs and entry numbers. Match a member's own sequence against each incoming stream at every other member, requiring equality throughout the overlap. Try lags from $-2$ to $2$. At the extremes just one triple overlaps.

For a candidate contact let $u$ be the index of reception at $j$ less the matching index of authorship at $i$, and $v$ the reverse lag. With starting indices $o_i,o_j$ and transit counts $t_{ij},t_{ji}$,

$$
u=o_i-o_j+t_{ij},\qquad v=o_j-o_i+t_{ji}.
$$

Require a positive sum and an even difference. Under equal transit the difference divided by two gives $o_i-o_j$. Require a connected set of consistent differences and never use a receiving stream twice. The strict reader rejects any link with multiple candidate matches. After seeing those rejections we allowed a second reader to use cycles. Definite links must span the patch by themselves. Then take each ambiguous link in order, requiring exactly one unused match compatible with the offsets. Neither reader searches all possible assignments.

**Checks against the hidden chart.** Every accepted window gave every internal link, no extra links, nine independent cycles with zero discrepancy and every relative offset correct. The round trip on every link was two entries. If each leg costs a strictly positive integer count, this also fixes each leg at one. With unknown continuous delays one can shift $o_i$ by $\delta_i$ and $t_{ij}$ by $\delta_j-\delta_i$ without changing any lag. Entry matching cannot rule out that freedom in a physical clock comparison.

## 2a · Predict a separate reading

Drop each member's excess initial words to start at the latest member. The smaller patch contains all 29 homes within four contacts and has 37 internal links. Use the first four aligned products on the ten-author mask to predict the fifth. The original plan for a second mask missed four homes per patch. The first lookup failed before scoring. The [amendment](MATCH_PLAN.md#mask-correction-before-any-score) keeps the smaller test and adds just those four homes for the paired test, giving 33 homes and 41 links. Use the first two aligned pairs to predict the following three. Here the third calibration request can coincide with the first withheld sign. This is a prediction across channels in a completed book.

| Starts | Masks | Strict accepts at 0, 58 | Cycle accepts at 0, 58 | Both active and aligned by cycles | Correct windows ignoring offsets at 0, 58 |
|---|---|---|---|---:|---|
| Original 128 | One | 120, 123 | 126, 127 | 67 | 59, 58 |
| Original 128 | Two | 120, 122 | 126, 126 | 66 | 3, 4 |
| New 64 | One | 61, 61 | 64, 64 | 36 | 26, 27 |
| New 64 | Two | 61, 59 | 64, 62 | 35 | 2, 0 |

All accepted windows under either rule predicted every withheld reading. Only active windows gave a phase. Every such phase and every available phase difference was correct modulo five. The last column uses all windows. The strict reader lost windows to ambiguity. On the original starts the cycle reader left one unresolved tie at 0 for each mask choice. Every other rejection came from disconnection, including both new failures at 58. The first series reuses the clock experiment. Only the second tests the amended rule on fresh starts. The table gives exact counts on those books. Tests sharing a book are dependent. New questions can produce accidental matches.

## Replay

The first series starts at seed 14388000, the second at 14389000. The [clock replay](CLOCK.md#replay) checks the first series. The [same Collider kernel](README.md#replay) gives the same authored page digest for the new series.

~~~sh
python -B -m model.candidate_laws.janus_echo.match
node model/candidate_laws/janus_echo/collider.mjs "$LDC/docs/kernel" --match
~~~
