# Can P still predict H's dates when the fast payments change?

**Yes, on one release.** P can use ten consecutive totals and at most one answer to “Did S pay me on this turn?” This recovered **both X report dates on H's own P count in all 74 releases**. Two releases give P identical totals for **72 turns** while H gets different dates. One named payment can matter more than a much longer record.

**2a and 2b.** Use the [same two bounded Level 202 placements](../README.md). P counts turns on its issue and receipt record. H counts receipts from P. F dates interventions by its own receipts from P. The counts can be matched on this preparation. We have no measurement of how soon P could communicate the forecast to H or of the elapsed duration of a payment.

## What split the tied readings?

After its three issues P receives one payment from H and zero, one or two others from S and F. Count the others, concealing both names. In the [follow-up](SINGLE.md) at P 662994, H 662999 had learned an X report at P receipt 15.

| Release | P’s totals on 31–39 | Slow advance | Later dates at H |
|---|---|---:|---|
| E30 | 111121111 | 1 | 46, 54 |
| G43 | 111121111 | 6 | 41, 49 |
| J33 | 111121111 | 3 | 44, 52 |

Nine such counts starting at 31 and one binary answer cannot always identify the dates. H's early reference and P's early S strip are the same. No funding labels or other late readings are supplied to this reader. On U30 and W43 the totals are **12112111** repeated nine times over 31–102. Their dates are those of E30 and G43 respectively.

## Why ten suffice

Use the S strip P recorded on turns 9–16. The three or four units divided at 22 advance that strip by $a=k+3(n-k)$ modulo eight where k goes to S and the rest to X. The [balance](../../../COUNTS.md) motivates the shift. Its action after the transient is checked on all eight splits at both placements. Through the comparison P, D and H have enough opening funds to issue three every turn even without income. Neither branch can change the other branch's intake from P.

**F misses P at most once in any four successive turns in the window.** The two saturated inputs guarantee at least two issues. A three-issue turn pays everyone and preserves the hand. A two-issue turn moves the hand back one place modulo three. To miss P, last in F's priority order, F must start at door zero and pay twice. Two such misses require at least two intervening partial turns.

Suppose the misses were only three turns apart, starting at j. The four hands would be 0, 2, 1, 0, all paying twice. Y must therefore be silent toward F on all four. F pays Y twice in the first three. If it also paid Y at j−1, Y must issue at least three times over those four turns and one of its doors pays F. If it did not, the only possibility on these charts is Y at door zero and F starting at door one with two issues at j−1. Then Y was silent then too, and the turn ending at door one at j−2 necessarily paid Y. Again at least three issues at Y are required in the silent interval. Extra nonnegative grants cannot remove these issues.

**Only shifts differing by three in either direction can tie.** Put the cyclic S payments at residues {0,3,5}. For two competing shifts to give equal totals, every payment unique to one shift requires a fast miss on its copy. Shifts differing by 1, 4 or 7 have disjoint supports, requiring three misses within eight turns. For a shift by two the unmatched sets are {0,5} and {1,6}. They force the distance-three pairs starting at residues 5 and 6 respectively, if those four-turn windows occur. Ten consecutive turns include seven possible starting residues, hence at least one forbidden pair. The reverse shift gives the same contradiction. No three shifts differ pairwise by ±3 modulo eight.

The [reader](single.py) enumerates all 36 ten-bit F strips satisfying the spacing bound. Add each to the eight rotations of P's early S strip, aligned to turns 31–40. Of **267** totals, **246** have a single rotation. The remaining **21** have two of opposite parity. Knowing n's parity suffices. Without it ask about S at one place where the two rotations differ.

P can even choose during intake. As soon as every remaining two-answer continuation of the prefix disagrees on the **current** S bit within its pair, inspect that bit. Skip prefixes with no such continuation. The 14 stopping prefixes cover every two-answer case. This permits seeing the count before asking about that turn. In the 74 releases the reader asked 26 times, including six where later counts alone would have sufficed. The [tests](test_disturbed.py) check every strip and every initial rotation.

For H's earlier X report at q in 9–16, predict the two dates t in 41–56 satisfying $t+a=q$ modulo eight. Each new report carried a mark making a round trip of three H contacts. The same a rotates the eight agreement bits at lag three from P's first S payment, checked 32 turns later. These are inputs to the [previous sign detector](../SLOW.md). This experiment measured the bits without running that detector on the new releases.

## A second way using job prices

In the [initial experiment](PLAN.md) on 64 of the 74 releases, move two units between S and X on paired preparations, leaving the fast intervention unchanged. The advance changes by four. At P's turns 36 through 39 take the bill for issuing 360 times on separate disposable copies. A bill rises by two minus that turn's S and F bits. Subtract each rise from its partner's rise. The result at turn j is

$$s_{j+a}-s_{j+a+4},$$

where s is P's early S cycle. The fast bits cancel even if their pattern changes arbitrarily, provided they agree between partners. The eight three-number words for j = 37, 38, 39 are distinct. Two consecutive differences leave ties. At P 662994, A30 and A40 both cost 71, 71, 72, 74. Their partner comparisons give respectively (1, 0, −1) and (1, −1, 0). H records 46 and 54 versus 43 and 51.

This predicted all **128 dates and 512 signs** on those same 64 releases. On 40 releases F differed from its early four-turn pattern during the three tests. Cross the schedules between partners in all 192 ordered controls. The decoder rejects 120, identifies a **wrong** shift on 40 and still works on 32. A recognisable triple alone gives no guarantee of a matched control.

## Replay and limits

Run **python3 -IBS test_disturbed.py** here. The [settlement replay](verify.py) checks 1,435,489 delivered payments, the passive marks through settlement and all 296 purchases across [the pairs](books.json.gz) and [ten additional releases](single.json.gz). With the [native environment](../../../README.md#replay), run **python3 -IBu acquire.py** and **python3 -IBu acquire.py --single**. Each compares both work orders to the archive. The ten-count reader is retrospective on the pairs. Its early stopping rule was devised after the controls were chosen.

These comparisons remove a steady fast reference from the calibration. They retain the saturated drive, early records and a finite family of slow shifts. Classical payments suffice. No conversion from work into energy or an observer's count into proper time has been established.
