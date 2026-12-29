# When does the center catcher receive the work?

The [static guide experiment](../PLAN.md) has a flat drive and a second drive with an odd spatial contrast added. Each pays **776 single launches**, including 24 at the central station. Both deliver exactly **24 science grants** to the center catcher at spacing four. The catcher can distinguish their arrival records. With the original source order it receives six versus seven science grants between the first two ticks of its paid clock. Changing only the order of the launches makes that difference disappear.

## An appointment on the catcher's own clock

Mount a working motor on a neighbour of the center catcher, outside the guide. Give it 75 grants. Its first job pays the catcher, which serves as the admission mark for one science grant. The motor finishes 25 full turns, with 25 paid receipts at the catcher even on the blank. The science grant travels along the resident guide until a vacant exterior station catches it. The motor has no contact with the active guide. Its other payees remain held, including one outlet also accessible to science. Each receiver’s book identifies which neighbour paid.

Each shot has a fresh set of vacant catchers and the same clock opening. The working guide doors carry over from the preceding shot in that campaign. On the first program the active guide gets one service opportunity between successive full turns of the motor. The science appointment precedes the motor payments in that round. This permission schedule and the remote funding trigger at the opening mark are supplied by the instrument. The 25 ticks are real received jobs. Their conversion to seconds, and their relation to travel on an autonomously running clock, remain uncalibrated. In the original-order trials the reader removes only entries identified as motor payments and checks that **every remaining science word** equals its counterpart in the earlier freely cleared single launch.

| Source order and clock setting | Level 3 first-bin readings, flat / flat plus odd | Level 202 first-bin readings, flat / flat plus odd |
| --- | ---: | ---: |
| Original increasing strip order, one full motor turn per science opportunity | 6 / 7 | 6 / 7 |
| Center admitted first, same motor | 7 / 7 | 7 / 7 |
| Original order, one motor payment per science opportunity | 14 / 12 | 17 / 18 |

## The held order test

At the faster cadence, a capture in the first bin is possible only if the launch is at the central station and its first funded job pays its catcher. Both drives have the same central dose. Earlier launches from other stations can turn the central door before the central launches begin. Its locally recorded ready doors predict exactly six first-contact captures on the original flat drive and seven with the odd contrast.

Now run the same 24 central inputs **first** in both campaigns. Their common opening predicts the same 24 complete science and motor records. Both levels confirm that prediction, with seven captures in the first bin. At later marks the two campaigns still differ. Even reordering the flat drive alone changes its first-bin count from six to seven despite identical doses at every station. Each run finishes with all working guide doors restored. Under the slower program each first bin groups the first three faster bins, which predicts every slower bin with the science paths held fixed.

## Predict the third contact from a local return

Select central launches on which the first neighbour pays the grant straight back. The center then pays its next cyclic door. Its surveyed order on Level 3 is left, right, catcher. On Level 202 it is right, left, catcher. Before looking at the third contact, its observers can therefore predict a capture after a return from the right on Level 3 or from the left on Level 202. The opposite returns must miss on contact three. A successful third contact arrives between receiver ticks three and four on the fine clock.

| Mount and source order | Returning from the left, captures / returns | Returning from the right, captures / returns |
| --- | ---: | ---: |
| Level 3, original flat or flat plus odd | 0/4 on each | No qualifying returns |
| Level 3, held center-first | 0/5 | 1/1 |
| Level 202, original flat | 2/2 | 0/4 |
| Level 202, original flat plus odd | 3/3 | 0/4 |
| Level 202, held center-first | 1/1 | 0/5 |

The center-first shots are identical across the two drives and count once per mounting. Choosing a fresh independent door uniformly would give a one-third conditional capture probability after either return. The surveyed next-door rule instead gives an exact prediction for each eligible shot, including the held right return on Level 3.

**OW-31.** These readings reject an exact temporal response that assigns each station a fixed contribution per launch age and simply adds it over this campaign. Under that account, reordering the same per-station doses could not change any bin. The measured early contrast has a more specific explanation in the recorded door at the instant a grant is admitted. A reflection-symmetric ensemble of other openings, an opening-dependent response and a calibrated atomic transition spectrum are separate questions. This assay measures the temporal distribution of received work on a supplied service clock.

Run `python3 -IBS read.py` to verify both [Level 3](level3.json.gz) and [Level 202](level202.json.gz) against the original science paths. Run `python3 -IB acquire.py` with NumPy to repeat the native appointments. [Replay](replay.json)
