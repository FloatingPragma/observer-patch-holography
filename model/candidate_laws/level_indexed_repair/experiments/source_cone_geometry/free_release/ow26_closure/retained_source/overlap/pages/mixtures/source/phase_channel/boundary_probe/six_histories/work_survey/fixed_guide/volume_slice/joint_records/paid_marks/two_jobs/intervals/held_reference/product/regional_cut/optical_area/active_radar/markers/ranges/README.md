# Can the four observers fix an area after they subtract the mirror's wait?

**Six of the eight preparations admit two different areas for the outer triangle at exactly the same tetrahedral volume.** The larger area is **25/16** times the smaller. The examples keep the three spoke lengths and all four caller calibrations fixed and fit every completed signal exchange on that preparation. On the other two preparations, even one directed travel time from caller 2 via mirror 1 and back cannot stay constant when the mirror delays its reply. These results use all twelve directed baselines on the fresh marker instrument. [Native marker records](../fresh.json.gz) · [Local shutter controls](../notch.json.gz) · [Registered comparison](PLAN.md)

## What elapsed time does a caller actually know?

Let A be the caller's first marked issue, B the mirror's first detection, C its first marked reply issue, and D the caller's first detection of that reply. Date the events on the caller's own incoming-credit clock. In that time convention the part spent outside the terminal mirror is

    (B − A) + (D − C).

This removes the entire wait from first detection to first reply at the mirror. It retains the waits at relays and the time for a detectable branch to arrive. The two label bits can spread over several routes. The records identify the arrival of a mark. Turning this duration into a physical light-path length would also require a propagation model.

The reader compares every local journal to the [original untouched clearance](../../../held.json.gz) after hiding the two marker bits. It matches the original tickets by directed door, ordinal and full payload, and verifies A ≺ B ≺ C ≺ D through these records. At each remote event the last preceding caller credit gives a lower date and the first subsequent one gives an upper date. Anchor D at its recorded credit. The three remaining dates satisfy these intervals and the four-event order. Conversely every strict choice within them extends over the finite paid order: anchor the caller's receipts and the four events, then put each intervening event a sufficiently small step above its latest predecessor. This works because all comparable anchors have strictly increasing dates.

For each completed shot, extrema on the closure of these intervals occur when each of A, B and C is at a credit bound or coincides with a neighbouring selected event at a bound. The exact reader enumerates the ordered corners. **All 384 fresh and 184 completed local-shutter shots individually admit every time strictly between zero and their measured upper bound.** Upper bounds range from one to eleven ticks of that shot's caller. These are sharp per-shot intervals. A common reconstruction of repeated identical work events also has to put each such event at the same date across the relevant marker copies.

## An actual mirror delay rules out one stationary range

In **01/10 EE and 11/00 EE**, run caller 2 and mirror 1 with fresh channels and the later launch. Caller 2 issues on entry 56 after its eleventh credit and detects the reply on entry 67, its sixteenth credit. Mirror 1 first receives the outgoing mark on entry 81, its sixteenth credit. With the prompt shutter it replies on entry 82; with three extra local credits it replies on entry 87. The delayed and prompt histories agree on the launch, mirror detection and final return, down to the same entry of each untouched work journal.

If the same underlying events have the same dates in caller 2's reconstruction, the pulse with the later reply has **strictly less** time outside the mirror. The difference equals the positive gap between mirror entries 82 and 87 in that caller's dating. The caller brackets it between zero and five of its ticks. Mirror 1 counts three of its own credits in that gap. No equality between the two observers' clock units was used. This excludes a stationary directed 2→1 propagation duration on these two preparations under the shared dating. A mirror-dependent route or time-varying propagation is a different physical possibility.

## Same ruler factors, same volume, different area

For the remaining six preparations, suppose each caller describes the four positions by a stationary set of reciprocal lengths. Relate its two-way propagation duration to its fitted length with one fixed positive conversion per caller. The choice below fixes those conversions once in the order 0, 1, 2, 3:

    1, 9/20, 9/10, 9/20 length units per caller tick of two-way propagation.

These are **supplied ruler conventions**. They can include the factor of one half in radar ranging. Each caller dates the entire paid order in its own reconstruction. Shared events retain their identities and order, and the four reconstructions agree on all six fitted lengths. The conversion numbers do not synchronize the four observers or date other homes' clocks by a constant multiple.

Place observer 0 above the centre of an equilateral base whose corners are observers 1, 2 and 3. Let the three spokes have length L = √(427/656). Compare a base of side b = 1 with a base of side b = 5/4. The altitude is √(L²−b²/3). The squared volume is b⁴(3L²−b²)/144. Both choices give exactly the same positive value. The three spokes have identical lengths in the two models. The outer triangle's area changes from √3/4 to 25√3/64.

The [exact chart witnesses](charts.json.gz) assign all the selected events in **each caller's** book at each of the two base sizes. They prescribe dates for the two rational spoke lengths 4/5 and 13/16 bracketing L. The reader fills the intervening events of the whole paid graph and checks every local order, tick date and round-trip equation. This gives **96 full event-order replays** for the six preparations. Interpolating the two date assignments to the intermediate L keeps every strict order, ruler factor, base length and linear round-trip equality. Each caller uses one dating across all shots for the stated candidate geometry. The example shows nonuniqueness of the area even if one adds a fixed volume and the same local conversion standards. Neither that chosen volume nor those conversions constitute an independently measured proper boundary.

As a separate calibration check, the reader attempts to date every credit at a second home as an affine function of credits at the first. All six pairs on every preparation exclude that description. On 00/11 EE, station 1 credits 72→73 require more than two units on station 0's clock. Credits 67→69 require less than one unit in total. No single positive conversion can meet both demands. Agreement on the identities and order of the exchanged events still holds.

Run `python3 -IBS read.py` to check the tickets, the enclosures, the calibration exclusions and all rational chart witnesses using the standard library.

The chart file stores a common denominator and the integer numerators of the selected event dates, in (home, local entry) order for each caller. To reproduce a certificate, give each distinct selected event one variable, fix all caller ticks, require a positive gap for every comparable pair, and impose the stated linear propagation sum for each completed shot. Maximizing the smallest gap on these rational constraints yields an interior witness at each endpoint. The [Lean lemmas](Range.lean) check the delayed-reply inequality and equal-volume and area identities. From the RER Lean project run `lake env lean /path/to/Range.lean`.

The [test with all six measured work lengths](work_ruler/README.md) fixes the conversions across both survey doses and replays the readings at the measured volume.
