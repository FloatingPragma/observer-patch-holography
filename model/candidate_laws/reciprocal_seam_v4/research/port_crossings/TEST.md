# What changes if the junction exchanges the two inputs?

L and R each take two independent sources at equal drop 0, 18
or 162. Use the [finite filter](../port_motion/HANDOVER.md).
Keep both unseen partners. In each comparison load one delivered
stock at A and one at B. Turn B from bearing zero to each of the
twelve bearings j using a half turn, with the identity at zero.

At H compare the two lists of spoke visits in the
[forecast](forecast.py). Both end with A and B full and C and H
vacant. The exchange arm moves the two inputs to opposite receivers.
The return arm retraces its steps. Use ordinary transfers into vacancies.
The crossing command compares an appended turn with the turns in
spoke order, following the [tree rule](../flux_turns/EXCHANGE.md).
Implement each turn by moving the delivered stock through neighbouring
ports. Neither an exchange sign nor a spin register enters the command.

## What would refute the comparison?

The two projected bearing inputs have squared overlap
s = (1 + n₀·nⱼ)/2 by the [bearing identity](../port_motion/ORDER.md).
If the closed transport gives a relative minus sign, the difference
rate is (1+s)/2. Repeating one axis at both active spokes should give
(1−s)/2. Keeping a distinct interior record should give 1/2.
Compare all twelve settings on each side at each drop. These are
predictions for a construction whose port phases and two-turn
relations have been explored. The two-stock records are held out.

Use the same 2³² trials and probability radius as the
[delivery](../port_motion/handover.py), with fresh random draws.
Allow the trace distance from the ideal preparations. Each lowest
pair has one seat direction times the projected port at this input.
Both lines together therefore have weight at least 1−2ε on the
target product when each has contamination at most ε. Projecting
the complete purification gives distance at most √(2ε) for any
outcome. This includes the remote references.

On aligned copies test the receiving clock and work after the
difference result. Then open the bridges on fresh copies and test
the charge per excess and the count-140 arrival against the
single-stock forecasts. A sign that changes those readings
would fail to identify the same delivered line. Keep the sum
and all preparation refusals in the accounting.
