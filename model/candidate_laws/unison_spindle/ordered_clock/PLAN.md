# Can complete clock readings fit inside both legs of a return?

Use [the controlled setting 1110](../contact_echo/CROSSED.md)
at L2-4286093 on Spindle and Loom. The final law remains open.
The 16 experiments there establish which arrival depends
on which launch. The [station test](../contact_echo/INTERVALS.md)
uses nine signs from 192 repeated hand measurements. Some
of those signs enter this analysis. The geometry of the
contact order and predicted power under both native laws
were examined before this plan. Keep the archived results
separate and also test on fresh repeats.

## 1 · What is inside a trip?

Receivers 0 and 319 compare the same measured contacts.
Use each comparison as one shared event. Within each
home order its three comparisons, then the local reading
and reset, then its next comparisons. Take the transitive
closure without ordering unrelated homes. Reports start
at zero. Denote by A the first comparison of 7 with 6,
and by B the third of 78 with 66.

Use seven ordered intervals, the four legs and three
separations of their endpoints. In order they are
A22 to B37, B37 to A41, A27 to B35, B35 to A38,
A22 to A27, B35 to B37 and A38 to A41.
Use only complete hands from reset to read whose two
events lie inside the interval. Require the previous
read at the starting home. The whole path may change
home. In a chain, require each reading to precede or
equal the next reset in the agreed order.

## 2a · What measurements count?

Use the port, link and analyser calibration of the
[earlier comparison](../contact_echo/INTERVALS.md).
Choose a chain in each interval maximizing the sum of
the angular separations between the native and stopped
forecasts, using angles $\arcsin\sqrt p$. Break ties by
the ordered list of sign indices, preferring the last
in lexicographic order. Withhold signs during selection.
Check the order and reconstructed probabilities by
independent calculations. On these settings B37 to A41
has just one eligible sign, from 66 to 78 in report 38.

Add 96 paired full settlements with hand streams 638192
through 638287 on Spindle and 637192 through 637287 on Loom.
Keep the same original appointment and field settings.
Repeat each run byte for byte and compare both deliveries.
For the first 48 indices also run a separate control
using Spindle with identity free turn during repair and
hand streams 639192 through 639239. Keep the interaction,
measurement, reset, delivery and consent rules. Use the
Spindle chains on the control. Require identical non-hand
files and firing masks. Retain all trials.

## 2b · Clock conclusion

Test lower bounds on the sum of angular changes relative
to the stopped reader along each fixed chain. For one
sign use an exact one-sided binomial limit facing the
native probability. For longer chains invert a likelihood
ratio against the native prediction, allowing an arbitrary
probability on each sign. Use the same rule for the control.
Allocate 0.001 per chain on each of five comparisons,
the two laws on the fresh repeats and on all 288 each,
and the stopped control. Also report the archival 192
alone as a retrospective check. Include all zero bounds.
Flag a positive result in the stopped control.

The three separations can help constrain the difference
between trips. The reported angles concern motion of
the calibrated hands. To translate to elapsed durations,
state the needed clock speed bound and which events must
share a time assignment. A path in the order can pass
through another detector than the one carrying the load
change. No signal speed, metric or particle is supplied.
