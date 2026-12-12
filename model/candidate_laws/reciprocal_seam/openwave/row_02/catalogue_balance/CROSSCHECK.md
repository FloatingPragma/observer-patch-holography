# Do the neighbours predict what a different receiver will read?

**Yes on all eleven eligible contacts.** Four receivers registered −3 thirds of e and seven registered zero. A zero cannot tell a neutral arrival from an empty receiver. All eleven receivers returned to their opening electric reading on the inverse exchange. This retrospective test identifies a transfer on a scheduled exchange. It supplies neither an energy reference nor a species measurement.

[Cases](crosscheck.json) · [Reproduce](crosscheck.py) · [Independent checks](test_crosscheck.py) · [Example in the Collider](https://ldc.floatingpragma.ai/catalogue.html#witness/all/6570457-6570458/3)

## Which records belong together?

Use the [quiet neighbours](../../row_09/quiet_witness/README.md) on shot 0, Level 202 radius 7,904, electric release `20261203-electric-seams-v1`. Manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The initial reports and signed idle comparisons come from [the sharp archive](../../../coupled/ELECTRIC_READERS.md). The neighbours' responses are calculated on matched preparations with the same incident field and zero magnetic contrast. A second experiment below changes the order of the measurements. Neither uses terminal weak signs.

1. Join the 489 catalogue mentions by the two enrolled offsets. Count each of 481 strict repairs once. Among 222 booked ends, 162 book back across the forming seam. The other 60 concern a third owner, spanning 59 distinct footprints. Verify the reciprocal addresses, slots, ports and reporting core.
2. Three of the 60 need a local answer for the neutral end. Of the 57 resolved by neighbours, 46 have occupied receivers. Keep every initially empty receiver after settlement. All eleven have a unique answer on the first, inner aperture. These are separate cases from the [two-hop lead](README.md).
3. If the original partner was neutral, the booked owner holds the negative single. Exchanging with a vacancy predicts +3 outward thirds there and −3 at the receiver. If the booked owner was neutral, both predict zero. Compare the two archived signs and the inverse. The cases give the source first on both contacts, each end as offset, slot and port. This is a consistency check against a separate record produced by the same charge rule. No claim of independent statistical draws follows.

## Can two listeners reconstruct the transfer without seeing the gate?

Take a replica with the same sharp opening. Perform only the chosen booking and insert one declared field step before the inverse. Omit the original partners, the receiver and every participant in a strict repair from the listeners. For a listener oriented from face L to face R, use the first change in thirds of e

\[
 y = \frac{2}{3}\left(\frac{t_R}{K_R}-\frac{t_L}{K_L}\right).
\]

Here each t sums oriented changes on the rim and K counts enrolled chart corners after the face merges. Only comparisons whose two sides are available enter the calculation. The experiment checks the observer formula against the Collider field step on all eleven booked openings.

In footprint 79044363935096, orient the forming seam from 1454645220 to 1454645032 and call its signed change u. Orient the booking from 1454645032 to 1454645035 and call its change v. On the three faces of 6, 6 and 120 corners, the first listener 1454645033 → 1454645222 reads y₁ = (−21u − 20v)/180. The second, 1454645044 → 1454645047, reads y₈ = (−u + 20v)/180. Other strict writes contribute zero to both. The readings −41/60 and 19/60 give

\[
 u = -90(y_1+y_8)/11 = 3,\qquad v = (-9y_1+189y_8)/22 = 3.
\]

A uniform absolute error strictly below 11/120 on each listener suffices to round both changes to the nearest multiple of three. Withholding the booking gives −7/20 and −1/60. A neutral booked source gives two zeros on this geometry.

Across the eleven patches, enumerate all strict charge outcomes including every nuisance contact, and booking or withholding, for **792** combinations. Every listener vector separates a sent negative, a held negative and a neutral source on its own patch. Sending and holding a neutral source coincide. Allowing arbitrary real currents on every strict contact and the gate, the two desired columns add two independent directions beyond the nuisance columns on six patches, three of them charged. Five patches need further constraints for this two-current inversion. These are exact calculations on this listener bank. They do not extrapolate to arbitrary incident fields or infer the charge of a freely moving body.

From the research root with the sibling Collider checkout and mounted archive, run

~~~sh
study=model/candidate_laws/reciprocal_seam/openwave/row_02/catalogue_balance
python3 -B "$study/crosscheck.py"
python3 -B -m pytest -q "$study/test_crosscheck.py"
~~~

The script checks the release manifest, observer directory and every accessed native block. It reads the existing [receiver program](../../row_09/quiet_witness/receive.mjs) and compares the result byte for byte with the committed cases. Use `--archive DIR` for another observations root.
