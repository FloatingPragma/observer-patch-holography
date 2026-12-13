# Which clock would distinguish the two prices?

**One changed timing rule makes the missing price difference visible. A phase on the contact can mimic it exactly.** Keep the [strict release](../release/README.md), both collar outcomes, the charges, the five-level service, the two disjoint layers in sequence and the common exchange angle. Compare the known assignments of [the same total price](STAR.md) on fresh copies. This is a test of a possible timing rule, outside registered v4.

[Calculation](visits.py) · [Controls](test_visits.py) · [Parent clock declarations](../../../reciprocal_seam/CLOCKS.md)

The first visit is 16–12 and the second 0–16. Read the two signs of exchanging the partners at the end, once with relative phase zero and once with a quarter turn. If 16 is empty, use the relay as in the release test. Include both locations. Write z for the complex sign, with the lower at 12 as the first alternative. Let u and l be extra portable work prices of the upper and lower above a vacancy. Test two hypotheses.

* Every stock accrues its price on every matched continuing record. Each alternative carries one upper and one lower throughout. The common phase cancels.
* A stock accrues this part of its phase only when its holder participates in the material visit. During the first visit both partners pay. During the second visit one pays and 12 waits. The sum on an active pair commutes with its exchange, even when the paying stock moves.

Consequently z = z₀ exp(−i(l−u)/6) on the second rule, with z₀ the independently required field and exchange calibration. The sign calculation exponentiates the local generators including the assigned prices. The ratio formula is checked separately.

| l−u | Real sign | Imaginary sign |
| ---: | ---: | ---: |
| 0 | −.986801 | −.150702 |
| −1/3 | −.976911 | −.205263 |
| 1/18 | −.988154 | −.141558 |

Every row gives the first line under the matched-record rule. In the visit rule the ambiguity is modulo 12π. The [bounded price interval](STAR.md) lies inside a single branch. A maximum absolute error of .001 in each sign, including the reference, bounds the difference error by 12 asin(√2 × .001 / |z₀|) = .017001 rounded outwards at the nominal records. A result centred at zero would leave at least .173368 − .000616 − .017001 > .155 in the smaller earlier neutral excess, **if** the price transfers to those nine holders with the same field reference and no other term.

Two holders alone always pay together, so three are minimal for this contrast among alternating two-party visits with one upper and one lower. The third holder need only offer a vacancy. No new label is required.

A contact phase charged whenever the active pair carries the lower gives exactly the same readings. In particular the assignment with l−u = −1/3 is indistinguishable from zero portable correction and that contact term. The alternative needs an independent clock and work calibration. An unequal bare weak price also fails to commute with the two transverse weak turns unless the breaking or its compensation is accounted for. The declared booked current algebra alone establishes neither a differential clock nor an invariant rest energy. [Related proper-time proposal](../../../reciprocal_seam/openwave/row_02/VACANCY_INTERFEROMETER.md)

Run `python -B -m model.candidate_laws.reciprocal_seam_v4.research.price.visits` from the research root.
