# Who knows the two homes are ready?

**2a · Observer comparison.** At the [Level 202 opening near B](COMPONENT.md),
281 and 283 can recognize the entire eligible pair from **two refusals**.
Compare appointment 11 at 281 with 9 at 283. Shot zero has both.
Neither future returns nor the placement bits are required. The register
at 281 already incorporates its mate's custody check. Without that
comparison its earlier local contacts would be insufficient.

[Four sibling records](appointment.json) · [Calculation](appointment.py) ·
[Tests](test_appointment.py) · [Appointment rule](../../SPEC.md#appointment-and-custody)

## 1 · Why this works

Add 1,565,594,000 to every home below. Use the same retrospectively chosen
path, enrollment and starting loads as in [the component test](COMPONENT.md).
On fresh sharp copies three fair placements matter.

* At 286–287 the mate from 281 moves away or stays. At 281–283 the
  other strict product stays at 281 or moves. Code 11 requires exactly
  that the mate moved and this product stayed.
* If the product stayed, the double at 283 has a last tie with 282.
  Taking 282's original single gives code 9. If the product moved to
  283 instead, the last contact is quiet and that moved strict product
  gives code 10.

Thus (11,9) is equivalent to singles at 281 and 283 with doubles at
both exterior contacts, 286 and 282. Each endpoint's only other
gateway abstains. No cycle or further eligible link touches this pair.
For the archived positive stock at 282, code 9 coincides with 283's
outward +4 on that last primary service. The refusal test still works
for the neutral and lower controls where +4 fails.

| 281 | 283 | Incoming booking at 283 | Exact weight |
|---:|---:|:---|---:|
| 2 | 10 | absent | 1/2 |
| 1 | 2 | present | 1/8 |
| 1 | 9 | present | 1/8 |
| 11 | 2 | absent | 1/8 |
| 11 | 9 | absent | 1/8 |

## 2b · A single receiver can also tell

Both one-sided alternatives are real. With 11 at 281, taking or leaving
282's single gives the same report at 281. With 9 at 283, changing the
mate's placement gives identical primary and outgoing appointment
reports at 283. The [public home summary](../../spheres.py) omits
incoming bookings. **After the booking comparison closes**, 283 can
use 9 and the blank incoming slot on the 281 link instead.

Indeed, when 9 holds but the mate stayed, 281 is the active end of an
intact pair (281 < 286). It wins the enrolled sibling ballot over 282,
the 280–283 proposal is declined, the two pointed frames are 8 and 14,
and 283 has no protected formed stock. A booking follows. At 283 its
electric entry on slot 0 goes from zero to −1 or −4 and back to zero
for the positive control stock. Equal upper stocks 4,4 give zero on a
real booking, so test **slot occupancy**, even when current is zero.
The archived electric slot is −128 (absent). The separate
[detector](../../detector.py) copy at byte 37 is also blank (255).
A blank is meaningful only on a completed, matched register. Elapsed
silence cannot stand in for it.

**Limit.** No registered grant on this edge coincides with readiness.
A grant would also run a booked measurement, a different operation
from a free visit. These decisions use terminal comparison records,
without inserting sharp measurements during coherent motion.
[Release](../../SPEC.md#release-and-detection) still needs an
independent start, fixed exterior, work and
[continuing matched counts](../../../reciprocal_seam_v4/SPEC.md#which-clock-and-which-order).
The single link would be forced on every such count. The primary
pass does not dispatch one. This settles recognition on this preparation,
leaving autonomous persistence open.

## Reproduce

From RER run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.row_04.appointment`.
The [exact custody sum](../../marginals.py) uses the eight preceding
services, dropping 287's later check. The [native booking rule](../../spheres.py)
uses the four sibling addresses translated together, preserving charts,
ballots, enrollment and address order. Only the possible booking's
electric entries are needed. The optional `extract()` reads four indexed
rows from the same mounted material files as the eleven-home test,
job `20261216-v5-r13952-02`, seed 2026120202, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The auxiliary records check the instrument. They require access beyond
the seven receivers' shared home reports. The bounded read verifies the
manifest without rehashing full arrays.
