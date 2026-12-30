# Predicting the second crest on another local clock

Observer 62737 detects a crest when all three neighbours pay in one intake and its next issue closes that intake. It can date the same event in two ways. It counts receipts from 63112, and separately counts its own issues to 62742 up to and including the closing issue. The two counts start at the opening of the local book. Every such tick has a matching entry at its other end. The archive reader pairs all tickets on both directed contacts in order and checks their payloads through settlement. [Original train preparations](../README.md) · [Two-tick books](../train.json.gz) · [Four-tick books](../long_train.json.gz)

**Forecast (2a, 2b).** At 64157, count receipts from 64132 between the two locally detected crests. Issues to 64158 give a second check of that interval. At 62737, read the first crest's issue count and add the gap measured by 64157. Reserve the second crest at 62737 for comparison. The result uses the near station's actual gap. It requires no source setting or clock conversion from the fitted spacing. This is a retrospective held-reading check on the two archived mountings of the bounded Level 202 experiment.

| Near receipt gap | Source waited one tick | Far receipt count at first crest | Far issue count at first crest | Predicted and observed far issue count at second crest |
|---:|:---:|---:|---:|---:|
| 2 | No | 5 | 4 | 6 |
| 2 | Yes | 6 | 5 | 7 |
| 4 | No | 5 | 4 | 8 |
| 4 | Yes | 6 | 5 | 9 |

Across the two spacings, two launch dates, two outer windows and three stations, all 24 local comparisons give the same inter-crest gap on both counters. Swapping the order of the two launch paths preserves every scored reading. On each blank both counters still run and no crest occurs in the first eleven enrolled intakes. At the middle station the independent payment records are incoming from 62748 and outgoing to 62744.

**What a radar clock would add.** On the immediate two-tick train, 62737 reads **six** outgoing payments at both the trough on its sixth intake and the crest on its seventh. The two counters therefore resolve different intervals. The waveform identifies the crest; the outgoing count dates it. Distinct neighbours witness the counts, but both clocks participate in the prepared traffic. The two launch paths set the pulse separation. These records establish two dates on the same freely propagating train, with neither a third crest nor an independent frequency standard.

For a radar comparison, send separately identifiable outbound pulses, match their echoes, record the reflector's wait, and date those round trips against these same local crest records. A blank and a changed wait can test the clock while checking that the science receipts survive. A third distinguishable crest would then permit a held timing prediction using the two calibrated standards. The existing work ruler measures purchase prices between these three receivers. The separately demonstrated radar clock uses other contacts. [Work ruler on this train](../work_ruler/README.md) · [Paid mirrors and imposed wait on the other mounting](../../../../particle_identification/energy/rest_pair/optical_x/common_radar/README.md)

Run `python3 -IBS read.py` here for the archive-only check. [Reader](read.py)

[Three travelling crests](third/README.md) test the far date when only the final launch spacing changes. A fourth station independently brackets the successful third arrivals.
