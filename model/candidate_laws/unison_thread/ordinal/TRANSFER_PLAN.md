# Can four contact comparisons bound the fifth on a second sphere?

**1 · 2a · 2b.** This freezes a new test on known Thread
L3-1513001 before reading these particular rankings. The
[three successful flat comparisons](projection.json) on
L3-1503001 set the choices. Use the same five target addresses,
the same three launch and wait pairs, and every one of the
1,275 other addresses as a source. Use the same active clocks
as in [the original plan](PLAN.md). Reconstruct the contacts
through 48 further active writes, requiring all five returns
resolved within the window. Include every table even on
failure. Each home verifies complete settlement before
selection. Keep the previously studied starts distinct.

Give every source an unrestricted position. Hold the five
target positions and the common offset hypothesis fixed as
in [the exact rank construction](projection.py). The trial
prediction uses the known rankings of targets 0 to 3 and
bounds how late target 4, the origin of that coordinate
construction, can rank. The prediction is falsified by any
strictly later label, subject to the timing assumptions.
Report the number of applicable comparisons, violations,
largest violation in writes and a witness. Distinguish
incomplete coverage. Verify the bound by the equivalent
exact test on all five ranks, replay the other receiver's
slots by a separate traversal, and check both a passing and
a failing control.

A successful ordinal prediction carries no information
about the absolute ranges. A failure may concern calibrated
offsets, the fixed constellation, the selected geometric
interpretation of potential contact paths, or their variation
between the two histories. These are conditional opportunity
tables. No message emission or optical detection is assumed.
