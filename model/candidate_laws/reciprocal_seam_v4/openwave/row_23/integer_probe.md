# Can a free material contact read a returned pulse?

**2a · Yes for the local electric change.** Two answers at Q predict
a change of +1 on B→C, in electric thirds, although no booking uses BC.
C can resolve it by counting lower arrivals. The same arrival rates
occur at two different total field works.

[Replay](integer_probe.py) · [Rates](integer_probe.json) ·
[Checks](test_integer_probe.py) · [Field comparison](../row_26/return_work.md)

## Prepare the field and restore the stocks

Use the [pulse-gap](pulse_gap.md) base inventory and balancing exterior,
Level 202 r3000, release `20261203-electric-seams-v1`, seed 2026120202,
shot zero, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups with supplied starting fields. Start with
zero magnetic entries. Add +1 around each oriented face selected by
1597177413→1597177415 and 1597177413→1597177421. The shared edge cancels.
These changes preserve every charge. At launch and field writes one and
two, their BC columns (0,1/18,17/162) and (0,0,1/54) cancel the base
blank (0,−1/18,−10/81).

Book the listed disjoint full exchanges immediately after write one
and their inverses after write two. With the stock restored, park all
faces and exterior contacts. On fresh copies release **only** B
(1597177784, lower 5) and C (1597177736, neutral 4) on BC with the
returned reading. The [free operation](../../SPEC.md) uses a separate
local count from release. The replay checks both endpoint exterior
sums against the actual terminal field. They may differ between trials.
This is a staged handoff of sharp inputs. It requires no propagation of
a coherent material superposition through a live face write.

## Predict the released contact

Q (1597177412→1597177456) continues the field on separate copies. Let
Q₂,Q₃ be booked minus blank at its second and third field writes. From
the [outside inverse](../row_26/return_work.md) the two oriented face
sums at BC are −18Q₂ and 180Q₂−162Q₃. Their contributions give

    E_return − E_blank = −(−18Q₂)/18 + (180Q₂−162Q₃)/9 = 21Q₂−18Q₃.

The two positive cases give (2/9,11/54). Errors at most ε per contrast
cost at most 39ε. The identity holds on all ten current columns. With
this blank only 12 of 91 matchings give integer BC inputs to the current
material implementation. The table gives representatives. Either of
the first two rows can add GA, EH or both. CD AJ BK can add EH, and
CD BK EF can add GA. These substitutions preserve the local shift and
difference-field price ℰ. The last column is the actual change W of the
declared field invariant on each displayed arm.

| Bookings | BC shift | C lower, count 1 | Odd, count 1 | C lower, count 2 | 1944 ℰ | W |
|---|---:|---:|---:|---:|---:|---:|
| None | 0 | .49969808 | .47349019 | .99718856 | 0 | 0 |
| BK DL | 0 | .49969808 | .47349019 | .99718856 | 64 | 58/729 |
| CD AJ BK | +1 | .49916168 | .45586442 | .99220539 | 148 | 101/972 |
| CD BK EF | +1 | .49916168 | .45586442 | .99220539 | 148 | 389/3888 |

Count every trial. For C alone, use count two without any earlier
measurement. Rate errors of .002 on each arm separate the two cases.
For a **signed** check use count-one lower rate p and, on independent
copies, the joint B,C odd rate o of the full exchange including the link.
Use the [calibration](blind_gap.md) at relative cuts 0 and −1. With a
common generator, r=(1/2−o)/p=d/g is affine in the incident flux, so

    (r_return − r_blank)/(r₀ − r₋₁) = 21Q₂ − 18Q₃.

No phase lift, absolute flux or price unit is needed. Here p>.49,
|r|<.09 and r₀−r₋₁>.03536. Errors .0001 per rate cost at most
e=1.09(.0001)/(.49−.0001) in r and 4e/(.03536−2e)<.026 in this
ratio. These are resolution requirements.

The two positive cases differ in W by 5/1296 despite identical BC
responses. BK DL also hides a nonzero ℰ. This tests field-to-contact
transfer on the prescribed schedule. It leaves the [controller work
meter](pulse_gap.md#which-extra-comparison-would-fix-the-unit), the
conversion of field counts to material time and any absolute rest price
open.
