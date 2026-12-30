# Six early receipts order all later comparisons on an isolated flight

**On 434 fresh launches the predicted order was correct on all 108 eligible comparisons.** This is an exact consequence of a single free surplus on level-indexed repair v0.1. The final law remains open. The result predicts which of two specified later receipts precedes the other if both occur. It does not say that either receipt will occur or how long the gap lasts.

## 2a and 2b · The prediction

Take two observers A and B. Use only a free passage on which a single unit can move and there is no further funding. Link the signed local entries by door and ordinal through the passage. The calibration requires agreement on the early order. A pair's separate journals need not themselves settle that comparison.

1. Stop calibration as soon as both have received at least three times. From the order so far retain just the last three receipts at each, in their combined order. This takes six letters.
2. Restart each local count at one on its next receipt. To date a later receipt numbered j of A, find the j-th A in repeated copies of the six letters. Do the same for B. Whichever position is earlier gives the predicted order.
3. Score only pairs of receipts **both after** the calibration cut. Compare to the complete matched order. Neither a later transfer index nor the number of receipts in another home enters the forecast.

**Proof.** In the [common-turn construction](README.md#2b--the-smallest-period-compatible-with-every-isolated-flight), every three local receipt intervals advance by one in some strictly ordered dating. This suffices without choosing a dating. Subtracting three from both ordinals preserves the comparison whenever both earlier receipts exist. For two queries in the same later block of three, step back together until both are among the retained six. For queries in different blocks, step back until one is in the calibration and the other is still later. This proves the rule for all pairs, including a flight that stops partway through either observer's block.

For example, the gravity team's [four reversals](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/README.md) at stations 0 and 16 came from the ordered word `ABBAAABBBAAABB`. At the first cut the observed prefix is `ABBAAAB`. Its retained six are `BBAAAB`. The three remaining A receipts and the four remaining B receipts therefore have order `BBAAABB`.

## Checks and coverage

The [protocol](ORDER_PLAN.md) fixed the decoder before acquiring the maximum-eight panel. Start with the same bounded Level 202 gravity preparation as the [nearby clock comparison](../../energy/rest_pair/outlet_calibration/reciprocal_bonds/extended_pickup/clock/free_return/recurrence/nearby_clocks/README.md). Independently fund sites 5, 12 and 25 with zero through eight grants, retaining triples whose maximum is eight. After clearance launch a single grant at 7 or 52 on separate copies. Check 5 against 7 and 0 against 16 on the same 434 launches. Earlier panels, complete spheres and the B clock are retrospective checks.

| Observers and source | Pair trials | Both received three | Both continued after the cut | Later comparisons | Errors |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5 and 7, original | 436 | 32 | 16 | 56 | 0 |
| 5 and 7, maximum six | 254 | 35 | 19 | 99 | 0 |
| 5 and 7, fresh maximum eight | 434 | 39 | 10 | 53 | 0 |
| 0 and 16, same fresh launches | 434 | 28 | 9 | 55 | 0 |
| 0 and 16, two gravity passages | 2 | 2 | 2 | 14 | 0 |
| Caller and neighbour, complete Level 0 | 108 | 72 | 60 | 276 | 0 |
| Caller and neighbour, complete Level 1 | 468 | 439 | 311 | 3,001 | 0 |
| N and K, [nine replies](BOND.md) | 1 | 1 | 1 | 484 | 0 |

The 108 fresh comparisons came from just 19 qualifying pair trials. A short flight often gives no test. Comparisons in one flight share receipts. The counts measure coverage and exact errors, not independent samples. Two independent service enumerations reproduced the full new acquisition.

**Can the comparison start earlier?** Runs with funding (1,8,7) and (3,8,4) and launch at 7 both start the 5/7 projection with `ABBA`. The next two receipts are respectively `AB` and `BA`. Thus no reader using only that two-each prefix can always order even the next pair. Repeating two marks per observer gave 37 errors in 124 fresh comparisons at 5/7 and 30 in 130 at 0/16. One mark gave 82 in 300 and 70 in 302. These earlier cuts test different sets of pairs.

This rule calibrates each flight anew. It neither rescues a fixed ratio of group receipt counts across flights nor extends the [period hypothesis to sustained traffic](TRAFFIC.md). Its prediction is ordinal. Proper time remains open.

Run `python -IBS order.py` for the comparisons. Run `python -IB sources.py` to reproduce the earlier maximum-six archive and the [new signed records](sources.json.gz), SHA-256 `750797be79e3882323c6cd1c4d3b7d7e4efddbf069b8f288bc613513099763b9`.
