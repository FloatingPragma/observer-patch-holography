# Which departure starts the echo clock?

The emitter can run two stopwatches on the same recorded flight. It starts the first at its initial issue. It resets the second every time it sends the still-unacknowledged unit again. It stops both on the first receipt from the named target carrying the reply label. Only the emitter's own outgoing entries and that addressed receipt trigger the stopwatches. This works live, without knowing which departure will be the last. The sole free science unit, the distinct clock relay, and the target's immediate, unfunded reply identify the events on these preparations. [Original pulses and controls](../README.md)

| Emitter → target | Preparation | Motor marks preceding successive departures | Mark preceding reply | Duration from first departure | Duration from last departure |
|---|---|---|---:|---|---|
| …788043 → …788132 | Formed C | 3, 7, 8 | 9 | (5, 7) periods | (0, 2) periods |
| …788132 → …788157 | Formed C | 3, 9, 14 | 15 | (11, 13) periods | (0, 2) periods |
| Either sightline | Vacant or directly stocked C | 3 | 6 | (2, 4) periods | (2, 4) periods |

Every timestamp lies strictly between the indicated motor mark and the next. Durations use the same uniform graduation for copies of each emitter's clock and allow arbitrary phases within each period. In both formed runs the unit came back twice before the target heard it. Its last departure went directly to the target, whose next journal entry paid it straight back. The controls reached the same target across five transfers and returned in one. The first-departure comparison therefore has the longer duration on formed C. The last-departure comparison has the shorter duration on formed C. In that last window the emitter records exactly one intervening clock receipt on formed C and three on either control. The full comparison matches clock payments to the relay's retirement tickets, including earlier incoming science traffic that shared its door.

One consistent dating gives each transfer 7/16 period and each forwarding wait 1/16. It gives the last formed round trip 15/16 period, the six-contact control round trip 47/16, and the two complete formed round trips 95/16 and 191/16. This is a finite routing and clock comparison. A residual gravitational travel time requires an independent prediction for the same route. Both held guides and both collar widths pass the [reader](read.py) on the [original signed books](../echo.json.gz). Run `python -IBS read.py` here.
