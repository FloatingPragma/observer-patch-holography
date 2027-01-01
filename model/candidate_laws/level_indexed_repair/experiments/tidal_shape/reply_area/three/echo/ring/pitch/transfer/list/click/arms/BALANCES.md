# What an additive reading would miss at 40

**2a and 2b · Bounded Level 202, seed 1486.** Can the measured balances give the energy of the observed rhythm at one conversion from frequency? Even allowing a different value at every station and a separate premium for every ready door, there is an exact obstruction. Two collections of records agree on all those totals. Their measured frequencies disagree.

[Acquisition and preparation](README.md) · [Registered books and purchases](registered.json.gz) · [Finite comparison](balances.py)

## Which records belong to the comparison?

Stop at 40's receipt 141. Keep the preceding entries at 40 and the issues that supplied these receipts. Include every local predecessor of those issues and repeat until no more entries are needed. Pair transfers by direction and ordinal. This uses causal order alone. Observers can reconstruct the comparison when they exchange their books. It does not assume 40 already has a copy of every book.

At each of the eight stations count the following on the resulting prefix.

* **Balance** is starting funds plus grants and receipts less issues. Use only the grants preceding the cut in that book.
* **Unmatched count** is the number of issues to this station inside the cut whose matching receipt is outside it. An unmatched payment can already be in the recipient's full history.
* **Next door** is determined by the starting door and the number of issues. Record its identity, allowing three independent prices per station.

Include the number of payments to the exterior collector and the actual shortfall for 40's purchase of 1,500 further issues on a copy. Check the frequency independently on 40's own return list at turns 281–300.

## An exact test with two collections

The [checker](balances.py) lists the eight funding plans in `LEFT` and `RIGHT` with positive integer multiplicities. Each side contains eight records counting repeats. The weights were chosen after inspecting the books to cancel the measured balances. Repeats are coefficients in a finite identity.

| Comparison | First collection | Second collection |
|---|---:|---:|
| Words at 19 | 2422, 4222, 2244 and five 2242 | 4422, 2422, 2244 and five 2242 |
| Sum of shortfalls at 40 | 5,556 | 5,556 |
| Payments to the exterior | 11,162 | 11,162 |
| Period two at 40 | 2 | 3 |
| Period four at 40 | 6 | 5 |
| Sum of cycles per four turns | **10** | **11** |

For each named station separately, both its balance sum and its unmatched count sum agree. So do the three counts of how often each door comes next. This holds under both receipt priorities. The histories and funding plans within a collection can differ.

Let $L$ be any constant plus a fixed linear combination of these balances, unmatched counts, door indicators, collection totals and purchase price. The two sums of $L$ agree term by term. If $L=A+B(4/T)$ throughout the comparison, with $T$ the measured period at 40, subtraction gives $B=0$. Even an approximate fit must miss at least one record by $|B|/16$ or more, by the triangle inequality. The coefficients need no positivity or conservation assumption.

This excludes identifying an additive balance of this form with the frequency of one mode at a common scale. It includes the terms in the [three-door energy calculation](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/source_normalization/README.md) applied to these eight workers. That calculation concerns a different source and remains intact. A mode energy could depend on correlations, a separately measured background contribution, the excitation count or a different physical clock. A driven return need not correspond to one quantum.

### A control on actual purchases

On one pair of 2244 and 2242 preparations, 40 pays **696, 701, 706** versus **696, 698, 706** at receipts 141, 142 and 143. The endpoint prices, both sponsors' endpoint balances and aggregate counts sent to the collector agree. At the first cut 1,396 payments went to the collector, leaving 1,628 units including unmatched payments. At the last cut those numbers are 1,416 and 1,608. The intermediate price difference is three. Across other pairs matched on both endpoint prices, the first collector total and 8's work frequency, the faster rhythm can cost **three more or three less** at the middle purchase. This defeats a fixed sign for that comparison.

## Which extra comparison distinguishes the periods?

On the 846 registered cuts at 40's receipts 141–143, count unmatched issues to **19, 38 and 3**, in that order. These three counts determine the period on the panel. Among subsets of the eight unmatched counts this is the unique smallest sufficient set. We found it by exhaustive comparison after reading the books.

| Counts | Period at 40 |
|---|---:|
| 110, 020, 100, 011, 021 | 2 |
| 111, 001, 010, 000 | 4 |

We kept this table fixed and widened the comparison to [all four- and six-unit openings](books.json.gz). Use every receipt at 40 in each of the seven local windows. The counts below are per priority. The comparisons overlap. The original forward runs helped select the rule.

| Domain | Correct | Wrong | Unlisted |
|---|---:|---:|---:|
| Designated openings, forward, outside the lone-grant interval | 4,440 | 0 | 0 |
| Designated openings, backward or hold, same windows | 8,880 | 0 | 0 |
| Designated openings, between the two lone grants | 1,695 | 390 | 135 |
| All other openings, all windows | 65,415 | 41,110 | 1,415 |

The same three counts can therefore accompany both periods. This is a conditional comparison on pooled histories. It neither determines an energy nor replaces 40's measured clock.

Run `python3 -IBS balances.py` to check the two collections, the purchases and all 846 registered cuts. Add `--all` for the wider test on 246,960 receipt cuts.
