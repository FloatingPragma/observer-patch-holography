# A return predicted without seeing either sender’s book

**2a and 2b · OPH-09, OW-26 and OW-27.** Four other observers compare their early records. Will 46 send payment 37 to 31? If so, on which receipt will 31 hear it, when will it next pay back, which payment will that be, and on which receipt will 46 hear the answer? The four readers predicted the entire result on **162 new purchases**. That includes 95 completed exchanges, 13 requests with no answer and 54 absent requests.

[Initial plan](PLAN.md) · [Further test fixed before acquisition](TRANSFER.md) · [Native acquisition](acquire.py) · [Prediction and scoring](read.py)

## What the readers get

Use the bounded Level 202 q97 apparatus, seed 1477, after 18[57]. Supply the [two possible openings](../../../../../SOURCE.md), the contact and door tables, the service rule and the other ten grants. A separate calibration with twelve units at all twelve buyers records 295 working stations for each opening. This covers the trials, including vacancies. The decoder receives neither the choice of opening nor the trial’s active stations, absorbed amount or duration.

On four matched registrations, 14 and 46 hear from 31, and 73 and 77 hear from 50. Each keeps a signed prefix and arriving marks. The [two grant proofs](../README.md) use at most 35 direct deliveries per monitored output. Run both possible openings with the measured amounts and discard a continuation only when it contradicts a signed prefix. Predict a return only when **every survivor agrees**, including on absence. The later check against the original books uses both native service traversals. These are dependent comparisons.

## The first test and what it missed

Start from grants of seven. Move one from 14 to 46. Vary the hidden grants independently from three through eleven. The first rule recovered both in 157 of the [162 trials](orders.json.gz). It fixed all signed books in 91 and the specified return in **155**. Telling the readers 5’s opening credit, 152 on A or 151 on B, selected every book in those 157. Five missing certificates and two undecided returns count against the first rule.

At grants four and eleven both openings predict arrival at 31 on 204 and dispatch of reply 37 after 206. They disagree on the last receipt at 46, **190 on A or 189 on B**. The first 128 signed entries at 14 agree. Entry 129 differs. Separately, the [two earlier cases](earlier.json.gz) with grants ten and six or ten and seven give respectively (202, 203, 38, 189) and (202, 204, 38, 189). An observer measuring only the last receipt would miss the difference at 31.

## Two refinements, then a new test

* If the first proof at 31 is missing, use all 35 direct payments at 14 and 46. Every rising direct mark gives the lower bound $g\ge m-h_m$. To bound the other end, let 31 issue three at each of its first 35 services. Count $H_i$ incoming payments there before service $i$ in this calculation. Every grant at least $\max_{1\le i\le35}(3i-H_i)$ produces exactly those saturated prefixes. Induction works because the other buyers then receive the same payments and the unspent surplus at 31 cannot change a full service. Both openings disagree with the observed prefixes in that entire tail. Test the remaining integers against all four prefixes. Exactly one opening and amount survive in each of the five cases. The grant search uses no assumed upper limit.
* If both openings still fit, extend 14’s prefix through entry 129 if shorter. Keep the 35-payment cap. Equivalence on a particular comparison requires agreement of the predictions. A different signed history elsewhere need not change this comparison.

Those changes recover all 162 original returns retrospectively. **Freeze both checks** and move another unit from 0 to 25. Keep every other setting and the same calibration. Score all [162 new trials](transfer.json.gz).

| Agreed prediction out of 162 | First loading | Further transfer |
|---|---:|---:|
| Original rule, return | 155 | 157 |
| With the grant bound, return | 160 | 162 |
| With both checks, return | 162 | 162 |
| With both checks, entire signed books | 160 | 150 |
| Also given 5’s opening credit, entire signed books | 162 | 162 |
| Both grants set to seven, correct opening, return | 5 | 4 |
| Same control, entire signed books | 2 | 2 |

The new panel has 20, 29, 45 and one replies after zero, one, two and three additional receipts at 31. The four readers’ evidence precedes the request in all 108 cases with a request on each panel. This checks ancestry, without assuming one reader receives every certificate by then. Where the request is absent the prediction relies on clearance of the finite continuation.

On the new panel, before extending 14’s record, both openings still fit in 54 cases, including **four completed exchanges with the same return**. After the extension, the twelve remaining ambiguous cases all lack a request. With 5’s credit the replay matches 39,014 signed books containing 1,599,164 entries. Agreement on this return is weaker than agreement on all accessible comparisons.

## What has been calibrated?

The input amounts are measured in paid work. Every date above belongs to the named observer. The grants explain the missing replies and the extra intake in the earlier miss on this apparatus. They do not convert a receipt into proper time, identify work with inertial mass, or separate time in transit from waiting. [Two different waits](../../flights/README.md) remain possible with fixed travel and the same local evidence. A physical test must fix or cancel that uncertainty and predict a second comparison, such as a released probe’s measured range.

Run `python3 -IBS read.py` here. With NumPy and a C compiler run `python3 -IB acquire.py` to compare both panels and the earlier registrations to native settlement. No change to the repair law was used.

## Can matching all available work remove the difference?

In this [retrospective comparison](contrast.py), match A and B at the same grants. The openings have cleared. At each buyer one unit remains, so the jobs it could pay for with everyone else held still equal the new grant. Elsewhere the available work is zero. The two openings even have the same occupancies at all 295 calibrated stations. Their next doors differ at ten stations. The equality of available work is for the opening, without assuming simultaneous later observations.

Require the same issue at the same count at 46 and **every signed entry at 31** from receiving it through the first issue back, including peer ordinals and credits. At 46 count both receipts to the return and intakes to the return. A new intake is separated from the last by an issue, since 46 retains one unit and spends at its next service after a receipt.

| Loading | Pairs with two answers | Matched launch and relay | Both counts differ at 46 | Only receipts differ | Only intakes differ | Neither differs |
|---|---:|---:|---:|---:|---:|---:|
| First | 47 | 19 | 5 | 2 | 2 | 10 |
| Further transfer | 47 | 20 | 4 | 0 | 2 | 14 |

For grants four and eleven on the first panel, the common launch follows 46[187]. At 14 entry 129 is from 31 on A and from 5 on B. On A, 46 hears 27 at 189 and pays 71 **before** hearing 31 at 190. On B it hears 31 at 189. An issue between the two receipts on A excludes a mere reordering within one intake. Conversely, four pairs preserve receipt counts and change the number of intakes. Neither count alone fixes how long the trip took in physical units.

**What survives a change of clock units?** Suppose each signed contact has a fixed positive time cost at its reader across these two purchases, possibly different for every peer, direction and directed ordinal. The span at 31 then agrees exactly. In the span at 46, A inserts just the receipt from 27 and the payment to 71. Subtracting any common positive multiple of 31’s wait from each return still leaves A longer by the sum of those two costs. Thus repeatable total travel, a fixed relative rate and these additive clocks cannot all hold together, even at equal opening work. A clock sensitive to earlier history could change this conclusion. The comparison alone does not locate the additional time on the route.

Run `python3 -IBS contrast.py` for the paired comparison. It uses the same two archives and their calibration.
