# Does 434 see the same two actions on fresh openings?

**No held opening reproduced the forecast.** On all 32 held preparations observer 434 received a second fresh ticket from 381, so it could start the test. None of the 24 complete windows contained either enrolled order. In the other eight, 434 recorded one more action before its book ended. The original discovery pair reproduced exactly on opening 1501. [Frozen reader and preparations](PLAN.md) · [Matched windows](outcomes.json)

| Opening | Next actions at 434 on placement 10 | Next actions at 434 on placement 11 |
|---|---|---|
| 1501, discovery replay | Receive from 371, pay 381 | Pay 381, receive from 371 |
| 1502, held | Pay 371, then book ends | Pay 371, then book ends |
| 1503, held | Pay 381, receive from 503 | Pay 371, receive from 371 |
| 1504, held | Pay 371, receive from 371 | Pay 371, receive from 371 |
| 1505, held | Pay 371, receive from 371 | Pay 371, receive from 371 |

On opening 1501 the trigger was ticket (381, door 0, ordinal 683), local entry 4132 at 434’s credit 2065 on both placements. The enrollment fixed the **second incoming 381 ticket since probe start** and 434’s **two immediately following local actions**. It allowed the trigger’s absolute date and position in the journal to change. The four held pairs give 0/4 in the discovery direction and 0/4 in reverse. Three pairs have identical literal continuations. Opening 1503 retains a placement-dependent difference in the local continuation, but the measured actions miss the forecast. [Discovery experiment](../README.md)

All eight placements per opening are included. On held opening 1502 all eight books end after the payment to 371. On 1503 six placements pay 381 then receive from 503, while two pay 371 then receive from 371. On 1504 and 1505 every placement pays 371 then receives from 371. These are direct comparisons on four deliberately specified fresh seeds, with 32 masks nested within those four openings. They establish the domain of this local-order reading and give no population estimate for other openings. A clock or gravitational implication would require a further calibration.

The acquisition uses the existing four source-location grants, clears them, then admits the ordinary 11-at-26 and 10-at-144 probe. It also repeats all eight preparations on discovery opening 1501 and checks the complete source and probe suffixes against both archives. The four books retained on each run are 434’s and those of all its neighbours. The independent reader checks both endpoints, ordinal, payload, journal entry and local credit of every ticket involving 434. A book ending means the ordinary finite probe cleared. No deadline in a global clock enters the comparison. [Four-observer books](books.json.gz) · [Native acquisition](measure.py) · [Independent reader](read.py)

Run `python3 -I -S -B read.py` here to check the outcomes. Run `python3 -I -B measure.py` to repeat all 40 preparations and compare their books with the recorded ones.
