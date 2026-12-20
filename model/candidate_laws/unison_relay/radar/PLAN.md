# A return timed by its sender

20 December 2026 before new acquisitions. Use the existing L0 Relay
law at reference period $\pi/(6\log 3)$ per active origin write.
The earlier [impulse measurements](../exchange/README.md) suggest
onsets at one, two or three further writes. We know those lags in
advance. A new local response has to come back to the original sender.

**1 · Apparatus.** Source edge 0 at homes 1 and 2 sends one unit
$s=\pm1$ on the first write. The control sends zero. Use the earlier
full turns, and set the two highest ballots at 1 and 2. Put a double
at responder T and a vacancy at a separate holding site. Hold both by sorting
their incident offers. On write g allow T to move to the first of
two available directions. Use these pairs of edge indices (A,B).

| T | Vacancy | A | B | Forecast outbound lag |
|---|---|---|---|---|
| 4 | 14 | 3 | 4 | 1 |
| 14 | 4 | 16 | 17 | 2 |
| 11 | 19 | 9 | 10 | 3 |

Set the immediately preceding closing errors at T to zero on A and
+0.001 outward on B. All other meter errors stay fresh. The shift
on a positive pulse should select A when available after the forward
lag. A negative or absent pulse should select B. In separate controls,
sort the offers to allow only A or only B. Prearrange holding offers
on both possible arrival sites from g on, so a moved load cannot
retransmit. Release all holds after 36, settle and require 20 matching
sealed deliveries and an opposite-order replay. Only draws change.
These are high resolution settings, including the externally scheduled
opportunity to respond. Do not infer natural rates from them.

**2a · Controls.** With g in 2 through 6 and each T, use common meter
streams for signed, neutral and restricted trials. Require exactly the
two specified impulses (one for neutral) in the first 36 writes, or
fail the preparation. For the positive and negative sends separately
compare both allowed with only A and only B. Confirm the selected
return matches the corresponding single-route reading throughout.
Measure the first shift of the *source edge* closing reading under
forced A versus forced B. The expected lag after g is the independently
registered outbound lag. Confirm zero target influence on this
channel before that lag and a nonzero reading there using a $10^{-8}$
tolerance. Require the same result after changing dwell from g=5 to
g=6. Vary the opportunity before first arrival to check for spurious
replies. Only identify an echo if the choice responds to the pulse.

**2b · Blind test on one sending clock.** Take 192 further independent
trials. Hide T uniformly among 4,14,11. Choose g=5 or 6 by a fair bit,
and s independently by another. The sender knows its pulse and the
opportunity. Give it only 1's imaginary loop traces, outward closes on
2–36 and corresponding next opening averages, without contact words,
appointments, seeds, responder readings or the other histories.
Forecast all three returning waveforms from the common angular field
rule with one transfer at the known opportunity using the above
direction prediction. Report exact location hits, one-sided chance
tail against 1/3 at 0.01, the full confusion table and summed log
likelihoods against no response, opposite choice and a one-write
timing error in either direction at threshold ln 100. Also test
reading both location and g with g withheld, using the six possible
templates and baseline 1/6. The trials are shared. Keep failures.
The operating clock, transfer calibration and effective geometry
are separate hypotheses.

Use default_rng([202612210,n,stream]), stream 0 for detectors, 1 for
offers and meters, 2 for blind settings, n=0 for common controls and
1 to 192 for independent trials. Source and responder never receive
a clock offset in the reader. Test any metric interpretation against
the recorded lag and against the independent angular chart.
