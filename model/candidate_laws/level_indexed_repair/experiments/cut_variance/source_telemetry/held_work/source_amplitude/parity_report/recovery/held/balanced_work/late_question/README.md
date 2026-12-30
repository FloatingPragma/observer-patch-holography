# Two earlier facts and a question that comes later

**An observer that uses both earlier facts can answer all 24 questions. An observer that follows just the last cue answers 12.** Both buy the same work, and every group of stations has the same entropy for its complete compact journals in the two experiments. The difference is visible to observers who match a specific question to a specific payment.

This tests level-indexed repair v0.1 on a bounded Level 202 region, opening 1502. The question, relay permissions, weights and decision rules are supplied apparatus. The law carries the messages and determines which actual payment a station can make. The final law and the physical calibration of the gravity source remain open.

## 2a · How much past information does the answer require?

Use the [compensated preparation](../README.md). At each of 0, 2, 4 and 6, a local admission marks the end of the first exposure. Call the first grant read by 2 and 4 respectively X and Y. Each is one if the near home received that grant. Relay all four readings to 30 as in the original experiment. Restore this same point for every question. In the [initial comparison](PLAN.md) placements 1, 3, 5 and 7 give each pair XY once with the other reports fixed at 0 and 1.

A pair of receipts at 30 is one if 15 pays before 47, zero otherwise. Each payer makes a full three-payment turn. Observer 30 has one local grant marking the beginning of each pair. After four reports, three new pairs ask a question. The first two new bits A and B select X (00), Y (01) or whether they differ (10). The last bit P asks for an inverted answer if set. All six questions occur on every placement. The correct answer T is the selected bit XOR P.

Observer 30 can put its funded turn before or after the independent turn of 76. On 51's clock, W is one when 51 pays 30 before hearing from 76. It can do this only if it already has a surplus. The [independent ticket reader](read_recall.py) matches the issue to the receipt in both cases.

| W | Funding from 30 at 51 | Payment at 51 | Marker from 76 at 51 | Receipt at 30 |
|---|---:|---:|---:|---:|
| 1 | 1746 | 1746 | 1747 | 1839 |
| 0 | 1747 | 1747 | 1746 | 1839 |

The same ticket (51, door 0, ordinal 583) reaches 30. Its arrival date alone reveals nothing about the answer. The four paid reports, three question pairs and decision cost 126 + 21 + 6 = 153 grants. They use 108 + 18 + 7 = 133 actual payments through the response. Local grant totals match at every station. The two source batches and marks cost another 16 grants. Their earlier funding positions can depend on the placement. We keep those positions separately for each placement and match them across all questions and decisions. Credit counts measure receipts.

In the first 96 runs the complete reader answered 24 of 24 correctly. The last cue alone gave 12 of 24. Reversing each response gave 0 and 12 respectively. The ordinary continuation after the response added identical compact words at every station, with 94,836 payments in all. The acquisition also checks equality of the registers that ordinary service uses. Subsequent ordinary inputs independent of the old journals cannot access those earlier distinctions on this cut, by the [same induction as for the two writers](../../../../../../../../../source_cone_geometry/free_release/ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/fixed_guide/volume_slice/joint_records/paid_marks/two_jobs/README.md#which-later-surveys-could-tell-the-inputs-apart).

**Memory bound.** Suppose a classical message is all that can pass from the earlier reports to the late question. No correlated side information is available. The four possible answer triples before inversion are 000, 011, 101, 110. Any two differ twice. A binary message splits the four triples into groups. For each group choose its majority in each column. A 2+2 split makes four errors among the 12 direct questions. A 1+3 split makes three. One group makes six. Inversion doubles these error counts. Thus one bit reaches at most 18/24. Sending X OR Y attains it by guessing all three columns with this bit. Conditioning on independent random coins gives the same bound. Perfect performance requires four distinguishable messages. The reader enumerates all encoders for one to four messages and obtains 12, 18, 20 and 24. The bound concerns accessible information at a cut, regardless of how the apparatus stores it.

## 2b · Same journal entropies, different answers

Include each selected station's whole compact word with its local funding positions. Omit the laboratory's external permissions and the name of the rule. At fixed placement only 30's word changes with the question before the response. It identifies all 24 placement and question pairs. The decision changes only 51's compact word. Both properties hold for the actual tickets, including payloads. The same cold opening and the common ordinary suffix leave these distinctions unchanged.

Let F be the selected answer before inversion. The complete reader pays according to P XOR F, and the other follows P. Give both rules an independent output reversal with common probability e by mixing the two measured actions. **Exchange P with P XOR F at 30.** The new prompt is equally likely when P is fair independently of the placement and selector. The switch leaves the actual answer at 51 unchanged when exchanging rules. The [replay](read_recall.py) checks this involution directly on all 24 words of 30, with six pairs exchanged. Every other station keeps exactly the same word under this pairing.

Consequently any subset of whole station journals has the same probability list up to a permutation, hence the same Shannon entropy under both rules for every e. Each individual station even has the same distribution on its original words. The initial comparison also verifies that fixed local prefixes at 30 transform by a permutation. The selector and both earlier bits are already available by the first receipt of the polarity pair. The argument does not transfer to arbitrary subwords or to relative entropy against an external reference that changes under the permutation. This proof also works for any relative weights on placements and selectors with an independent fair P. A constant polarity breaks the symmetry. On the twelve direct questions without reversals, 51 pays early six times under the complete rule and never under the last cue.

### Which fact can the payment recover?

At e = 0, station 51 can predict T without error in the complete arm. Its minimum error is one half under the last cue. For P the answers exchange. In both arms one fair bit passes between the two complete books. What changes is which bit. An estimate based on generic shared information alone misses the difference.

For an independent reversal probability e, write h(e) for binary entropy in nats. The table gives mutual information at the balanced preparation. Its entries follow from the recorded two-by-two frequency tables. For example T and W agree with probability 1−e in the first arm and are independent in the second.

| Which record of 30 is compared with W? | Uses both facts | Uses last cue |
|---|---:|---:|
| Whole compact journal | ln 2 − h(e) | ln 2 − h(e) |
| Correct answer T | ln 2 − h(e) | 0 |
| Inversion bit P | 0 | ln 2 − h(e) |

At e = ¼ the joint entropy derivative with respect to e for each nonzero row entry is **+ln 3**, since each individual distribution stays fixed. The independent cells have zero derivative. This gives three different, testable predictions for an independent measurement of normalized area slope, conditional on the [fixed-volume stationarity hypotheses](../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean). With the named joint entropy supplying the whole variation at a saturated reference on each arm, the pairs of slopes must be (−ln 3, −ln 3), (−ln 3, 0) or (0, −ln 3), respectively. A reader using only the identical later ordinary words gives (0, 0). These paired predictions need a separate qualification of the volume and entropy premises on each arm.

For the [omitted source](../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean), identifying the ordinary entropy and stress, the full physical entropy variation, the area calibration, the geometry and their errors remains essential. The [screening bound](../../../../../../../../../../../../../cosmology/oph_dark_matter_paper.tex) uses the recovery error for a specified target. A zero error forces a zero omitted source only if that particular bound is established for that particular physical target. A positive error allows zero source too. No control here establishes that gravity selects T, P or these complete books. An assignment of origin or intelligence needs further evidence even if one of the three predictions holds.

## 2a and 2b · Held questions and a fixed circuit

In the [held comparison](HOLD.md) change the fourth source bit at 6. Use placements 9, 11, 13, 15, with the same 24 questions and the same instrument. On every arm the payment to 30 has the same ordinal and reception date as before.

| Response after the question | Correct of 24 | Payments before the marker | Last interval has 4 or 5 events |
|---|---:|---:|---:|
| Ordinary service after the last grants | 12 | 0 | Outside this forecast |
| Use P alone | 12 | 12 | 0 |
| Retain X OR Y, then invert according to P | 18 | 12 | 18 |
| Fixed circuit reading X and Y | 24 | 12 | 12 |

The circuit computes the exclusive OR of P, (X AND NOT B) and (Y AND (A OR B)). It needs no learning or search. The readiness of the payer and the actual ticket are measured on the law. The choice to use this circuit is part of the instrument. All three mounted programmes have identical entropies of complete station subsets by the same permutation proof. Each is P XOR a bit determined before reading P.

The [free response](read_held.py) keeps the four earlier reports and question apparatus, then admits the very same three final units at 30 and 76 and removes all service holds. On every placement and question, 51 receives the marker at 1746 and pays at 1747. All 94,843 issues through clearance give the same fresh compact words in all 24 free trials. The issue totals per door, stocks and final receipt counts agree with those of the mounted runs after clearance. Only the response stage here is free. A rule that used another record, a different opening or a different task could give other results.

### A comparison that can tell the difference

The [two-writer intervals](../../../../../../../../../source_cone_geometry/free_release/ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/fixed_guide/volume_slice/joint_records/paid_marks/two_jobs/intervals/README.md) motivated a separate comparison on the present preparation. Form the causal order from the local sequence at each station and a directed edge from each issue to its matched receipt. Start at 30's receipts from 15 through door 2 of 15, ordinals 629, 630, 633, 634, 635. End each interval at 51's receipt 1747. Count the events strictly between the anchors. The [interval reader](intervals.py) found on the initial 96 branches, then predicted on all 72 held mounted branches,

    counts = (14, 12, 7, 5, 3) + (X, Y, A, B, P) + 2 W (1, 1, 1, 1, 1).

The first payment of the marked pair leaves one more intervening event at 30 than the second. When W is one, the funding receipt and the outgoing payment at 51 also lie inside the interval. These are causal comparisons, without a common clock. The last count is at least five exactly for an early payment. Subtract the baselines and take each remainder modulo two to recover the five question and input bits. Comparing them with the payment recovers every score from the counts alone. The last count averages 4.5 for all three mounted policies. Its distribution differentiates the three policies, but the distribution alone cannot tell the perfect rule from its reversal on the original inputs.

An additional retrospective control joins each issue and its receipt into one ticket. The last interval then has 2 + 3P + 2W intervening tickets. The earlier Y interval gives 41 + 3Y + 2W on the original placements. That formula fails on the held placements, which give 43 + 3Y + 2W. The two orders have different paths. The forecast above used separate events. No interval here is calibrated as a proper area, distance or duration.

## Replay

The source is the [held opening](../../README.md) with the [original relay](../README.md). The [initial archive](recall.json.gz) stores all questions and decisions, local funding cuts and the common continuation. The [held archive](held.json.gz) also stores the free continuation. A repeated suffix is saved once after checking equality on every native replay. The first placement checks match earlier funding positions within each placement and totals across placements, since the two complementary exposures themselves change where the early grant arrives.

Run here with Python. The first three commands check the readings with the standard library. The last two repeat native acquisition with NumPy and a C compiler.

```sh
python3 -ISB read_recall.py
python3 -ISB read_held.py
python3 -ISB intervals.py
python3 -IB acquire_recall.py
python3 -IB acquire_held.py
```

These measurements concern this bounded opening and its actual clocks. Independence of the rim, processing costs outside the payment books, a self-built apparatus and an astronomical interpretation have not been established.
