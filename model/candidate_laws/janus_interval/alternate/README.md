# Can one contact bit delay the first detectable change?

**Yes.** After a late pulse from 0, homes 57 and 62 both see their first negative product at position eight with an empty opening. Two background marks move the first negative to eleven. At each fixed background every earlier entry in the receiver's journal agrees with the pulse absent. Disabling the contact bit removes the difference between backgrounds.

This is a control for [Janus Interval](../README.md) on 80 homes. Janus is the reference candidate and the final law is open. The observations below apply to the named rule and preparation. The [experiment with disjoint patches](../PATCHES.md) used the original rule. Its localization bounds have not been established for the alternate rule.

The [paired test](PAIRED.md) uses the same alternate rule for a fixed clock profile and a pulse in each direction. One opening comparison resolves an ambiguity that survives all passive angles.

An [exterior test](SILENCE.md) finds an exact loss of information. Four additional pulses can leave every record at distance three or more unchanged.

## 1 · What is changed?

An opening product can be read from a copied first report even when the field moves slowly. Here the opening is identical in each pulse and no-pulse comparison. At position one a sender reverses one pole once. This changes its product without changing the verdict. Later replies travel to direct neighbours only.

The [alternate rule](alternate.py) initializes one bit per contact at zero, toggles it on a disagreement of products and acts on that disagreement only if the previous bit was zero. Both endpoints compute the same bit from their copies of the previous products. The ordering and settlement argument is unchanged. The short response is still selected by odd disagreement count before any decisions are skipped. The [classification](../TRANSIT.md#1--what-is-forced-without-another-input) explains why this control tests the remaining alternative in the stated reversible one-bit class.

## 2a · A single receiver

Launch position zero is local to each home. The reader needs only the product of first signs on its three authored pages at each position. The [plan](PLAN.md) chose the backgrounds and paths by calculation. The [receipts](results.json) give these first negatives with a pulse. Without a pulse all four receivers stayed positive throughout the relevant books in every corresponding arm.

| Sender | Receiver | Background | Interval, empty or marked | Alternate, empty | Alternate, marked |
| ---: | ---: | --- | ---: | ---: | ---: |
| 0 | 57 | 21, 78 | 8 | 8 | 11 |
| 0 | 62 | 21, 78 | 8 | 8 | 11 |
| 3 | 13 | 7, 74 | 6 | 6 | 7 |
| 3 | 18 | 11, 69 | 6 | 6 | 7 |

Through the first negative the receiver makes long comparisons except for a short one at that final change. In the [declared angular units](../DERIVATION.md) an arrival at position $j$ thus gives $2j-1$ from the receiver's opening. In particular 15 changes to 21 in the first two comparisons. This counts the whole local interval from the opening. The pulse is later than the opening. No emitter time has been subtracted and the two histories have no supplied common physical origin.

## 2b · Exclude an earlier trace

At a fixed background compare the two hypotheses at common draws for the entire screen. The product recursion fixes every disagreement, skip and question class independently of the fresh poles. The [calculation](trial.py) builds those decisions from undirected edges. It checks every author's predicted products and response classes against the full settlement.

Let the first negative be at position $j$. For the receiver the calculation checks equality of the three contact actions and the question class for every word before $j$. For its direct neighbours it checks every word before $j-1$. None of these homes is the sender. With the same opening, the same choices and common draws give identical pages by induction on the writing rule. Their received words may differ elsewhere but cannot affect these pages except through those decisions. All copied first reports are unchanged. The delivery order is fixed by the chart and entries. Thus the **entire receiver prefix** is the same under this coupling. The two distributions of that prefix are identical. In particular a different reader cannot detect the pulse there. The equality is between pulse absent and present, with the background fixed. Comparing backgrounds themselves could reveal the marks much earlier.

At the listed position at least one incoming product changes and the receiver's own product differs with certainty. The complete journal comparison and ordering tests use matched runs. The first negative can be read without access to a second run. The two receivers of 0 are separate confirmations on one preparation.

The sender keeps its own products and response choices between backgrounds through the earlier arrival. The extra count has a local mechanism. Intermediate contacts can ignore an otherwise effective difference. The example establishes an interaction in the recorded response. Interpretation as an independent clock change, a physical travel delay or gravitational focusing is open.
