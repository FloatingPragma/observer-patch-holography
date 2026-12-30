# How closely do the original payments date a crest's departure?

**Observer 62737 can identify two neighbouring events around every tagged departure without adding any payments.** On the chosen pilot clocks, every common tagged travel time strictly between zero and half a period fits all the observed orders. The two neighbouring events can even have identical exact dates in the 1/8 and 1/4 accounts. The comparison gives a specific target for a separate instrument.

Use the [unchanged train and its labels](../README.md) on the bounded Level 202 preparation. F is 62737, R is 62742. Fix F's receipts from 63112 at integers and R's receipts from F at integers plus 1/2. This is one compatible rate and offset choice. Look only at each local order and the matched payments among the 17 recorded stations. A common positive duration D for the tagged legs is the hypothesis under test. Other payments can have different durations. The [additional exchange with 62832](FOUR.md) tests the stronger rule that ordinary payments and tagged ones take the same time per measured work length. [Test design](PLAN.md) · [Settled books without a purchase](../survey.json.gz)

## A local reading within the period

On all 24 requests, count k receipts from 63112. F then pays 63112, R and 62832 in that order. R receives that request at its own tick k. For the first request F's three payments are at entries **46, 47, 48**. For the second they are at **58, 59, 60** or **70, 71, 72** depending on the train spacing. Deleting the last source path removes the second request. Removing labels leaves the same direction books. The issuing and receiving entries are real measurements. Fractions of a period below are assignments tested against those records.

The departure must be strictly after F tick k and strictly before R tick k at k + 1/2. Thus **0 < D < 1/2**. The following two reconstructions use the same neighbouring dates.

| F event | Phase if D = 1/8 | Phase if D = 1/4 |
|---|---:|---:|
| Receipt from 63112 | 0 | 0 |
| Payment to 63112 | 1/8 | 1/8 |
| Request to R | 3/8 | 1/4 |
| Payment to 62832 | 7/16 | 7/16 |

**Full record check.** Across both windows, both spacings, the complete and shortened trains and the two waits, the [reader](read.py) constructs the two assignments for 457,984 journal entries counted across 16 histories. Only 48 dates change, the F departure and F return of each exchange. Every other entry, including every event at R, keeps its exact assigned date. A further check treats the two waits as different choices of labels on one underlying timeline per opening. It satisfies both waits at once for each D, allowing the F entries used by either choice to move between the two accounts.

The construction pins the clocks, the two adjacent payments and the tagged endpoints. In causal order assign each remaining entry the larger of its two latest predecessor dates plus a small positive increment. The increment is one thirty-second of a period divided by one more than the number of entries. Check each fixed entry against its predecessors and verify every local and matched edge separately in both assignments. This is an existence proof for these orders.

## Why every intermediate duration and both open ends are possible

Start with the joint construction at D = 1/4. The request phase is 1/4. An R reply leaves at phase 1/2 + a/4 for a in {1/8, 1/2, 7/8}. It reaches F at phase 3/4 + a/4. Distinct choices of a allow two successive replies within a single clock period when changing the wait.

Choose any 0 < d < 1/2 and put m = min(d, 1/2 − d). Apply the same strictly increasing piecewise linear change of phase in every period, keeping 0, 1/2 and 1 fixed. Send the request phase to 1/2 − d, the three reply phases to 1/2 + am, and the respective return phases to 1/2 + am + d. Their order is preserved because the spread of the three reply phases is 3m/4 < d and the last return is before 1. Interpolate between the listed phases. Every matched and local order survives. Both directions now take d. In this continuum construction the other event dates may move. The stronger fixed-neighbour result above concerns the particular pair 1/8 and 1/4.

**A measurement that could decide.** Suppose an independent clock dates the payment to 63112 just before the first request at phase 5/16. Then only D = 1/8 of the two examples fits. Dating the following payment to 62832 at 5/16 instead retains only D = 1/4. The reader verifies both controls on every history. An uncertainty interval strictly inside (1/4, 3/8) preserves the ordering exclusion. No such fractional reading is present in the books. A bought clock must preserve the original science words and establish its own phase against the same pilot. These bounds apply to this tagged channel and clock choice. Converting its duration into physical distance or identifying the signal as a photon requires additional premises.

Run `python3 -IBS read.py` for the two full assignments, the joint wait checks and the controls. The [parent acquisition and replay](../README.md#reproduce) supply all input records.
