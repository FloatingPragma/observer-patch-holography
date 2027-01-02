# One more entry at 8 predicts a report at 40

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, opening 1486.** With a local count of signed payments, observer 8 identifies the binary answer P of 40. The same two payments also test a [tradeoff between clock variation and waiting](ONE_PERIOD.md). A [pair in the wider square](EXPANDED.md) also rules out prompt registration under a common local calibration. The binary result uses the law's own records. It requires neither steady receipt clocks nor a flight model.

## Which answer?

Use [the two sponsor reports](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md), shift s. At its receipt $41+2s$, 40 reads the most recent count delivered from 19. Its binary answer P is one if that count is $38+2s$, zero otherwise. The other answer Z is the count from 40 reported to 19 at receipt $42+2s$, minus $40+2s$.

The two local events at 8 are X, receipt number $20+s$ **from 3**, and Y, issue number $39+2s$ **to 19**. Count each directed contact from one. The first local grant at 8 gives a way to choose both without knowing s. At admission, 8 has already received $10+s$ times from 3 and paid $19+2s$ times to 19. Choose the tenth and twentieth further occurrences respectively.

**Rule fixed before the square.** Predict one if X precedes Y or if 8 pays 21 between Y and X. Otherwise predict zero. The rule was found on the earlier settings. It passed all 512 trials in the square below, including all **432** settings outside the two earlier threshold menus.

**Shorter reading, checked retrospectively.** Stop just one signed entry after Y. Answer one if X has already occurred by Y or that next entry pays 21. No later content, signed positions at other sites, incoming marks, grant sizes or clock calibration enter. We checked this shorter version and the stopping grant on every record.

## What changed on the executable law?

At shift zero vary the receipt thresholds of the last purchases at 8 and 23 independently over all integers from 112 through 119. Repeat at both registration priorities, both routes and both instructions. Each setting uses [the existing acquisition](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/three_probes.py) with [the two-reading purchase rule](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/two_readings.py). Both traversals of the service give identical receipts, grant positions, sponsor reports and stop bills. These are repeated finite preparations, with no physical probability weights assigned.

| Evidence | 40 reports $37+2s$ | $38+2s$ | $39+2s$ | P correct |
|---|---:|---:|---:|---:|
| Earlier 992 settings and 12 grant controls | 32 | 876 | 96 | 1,004 / 1,004 |
| Native square | 60 | 200 | 252 | 512 / 512 |
| Subset outside the two menus | 52 | 160 | 220 | 432 / 432 |

The last row is part of the second. Of the square, 72 are exact repeats of the earlier two-reading panel and eight repeat the [additional threshold](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/THRESHOLDS.md) $(113,117)$. The comparison with previous work concerns the indicated native menus. Some settings had also been modeled in a chart.

**Two readings in one trial.** Apply the existing [reader at 23](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/thresholds.py) without refitting. At 23 remember whether the entry after receipt $60+6s$ is another receipt. Combine that bit with the six entries after receipt $117+6s$. This predicts Z correctly on every square setting. Dropping the earlier bit costs 48 answers. Two of the 20 six-entry words occur with both answers, excluding any reader of just that window. With P read at 8, the joint counts at the sponsors are

| | $Z=0$ | $Z=1$ |
|---|---:|---:|
| $P=0$ | 236 | 76 |
| $P=1$ | 176 | 24 |

This transfers both readouts between observers. The balanced preparation weights used for the earlier two-mode marginals are a different experiment. The counts here do not derive a quantum probability rule.

## Can 8 always know before 40?

Only on part of the domain. Call the target registration at 40 T. Use local order and each matched issue before its registration. Starting at T, take the latest previous input along each possible simple path back to 8, carrying the matching issue position upstream each time. The paths go from 40 through 23, then through either 10 and 3 or 38 and 21, to 8. A repeated station cannot improve the bound since an intervening return goes forward on that same book. Taking the later result gives the **last entry at 8 in the measured causal past of T**. Its signed position relative to Y is

| Raw count at 40 minus $38+2s$ | Position relative to Y |
|---|---|
| −1 | −8 |
| 0 | +1 or +2 |
| +1 | +3 or +4 |

Thus the shortened reading lies before T in 972 of the earlier 1,004 trials and in 452 of the 512 square settings. In the other trials the two events are unordered. The reverse path check also excludes T preceding the shortened reading. These arrows establish order. They do not imply that the predicted bit has been sent.

**There is no always-early correct local reader on this menu.** In every −1 case compare the same priority, shift, route and instruction with threshold 114 at 8. Keep 23's threshold in the square and use 118 there on the earlier two-reading panel. The other trial answers one. At 8 the records agree through Y minus eight entries, including the grant history and every incoming pair of counter marks reconstructed by [the delivery rule](PACKETS.md). Any rule guaranteed to stop by the last available entry on the −1 trial must stop with the same answer in the comparison trial. This is an exclusion for a reader of that local history, without a separate signal or a setting label.

## Two controls on the amount of information

Take ordinary priority, route 1 and instruction 1, with s zero. Use zero-based rows 231, 253 and 255 of the square, corresponding to $(116,119)$, $(119,117)$ and $(119,119)$.

* The first two signed histories at 8 agree through Y, entry 233. Their next entries differ and 40 reports 38 and 37. Even an arbitrary signed-prefix reader therefore needs the extra entry in the worst case. A record of the grant itself could distinguish this pair sooner.
* The last two **entire signed books** at 8 agree, yet the raw reports at 40 are 37 and 39. Both give zero. Even the grants and incoming frames through entry 234 agree. A later incoming mark is additional information.

## Replay

Run **python3 -IBS relay_square.py** to verify [the archive](relay_square.jsonl.gz), the prior panels, local comparisons and causal cuts. Run **python3 -IB relay_square.py --native** with the simulator environment to rebuild the square in both traversals and compare every row. [Reader](relay_square.py) · [Contacts in the original archive](PACKETS.md) · [Clock and delay test on the original panels](ONE_PERIOD.md).
