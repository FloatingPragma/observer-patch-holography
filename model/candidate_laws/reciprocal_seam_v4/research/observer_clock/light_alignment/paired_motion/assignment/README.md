# Can observers tell whether two paid charges exchanged?

**Two extensions give the same one-charge energy and
motion on the paired release, including a lowest line
at .16417 radians per matched count. Their
two-charge position contrasts have opposite signs.**
The distinction comes from memories at the contacts.
A sharp charge placement fails a separate test for spatial
spin. Neither observation establishes an electron mass.

[Survey and preparation](../README.md) · [Plan](PLAN.md) ·
[Exchange proof](EXCHANGE.md) · [Spatial test](SPIN.md) ·
[Calculation](experiment.py) · [Tests](test_assignment.py) ·
[Algebra](Assignment.lean)

## Which releases?

Observer 0 at 1597151118 and home 1597151106 use
the Level 202 radius 3000 bookings of
`20261203-electric-seams-v1`, seed 2026120202.
The manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use the two [checked extracts and local clocks](../README.md).
The archive supplies the contacts and registrations.
The pulses, additional memories and charges are calculations
on an extension. No Collider detection enters the counts.

Each home grounds its own copy. Use the
[terminal return](../WORK.md), the shared mean hold,
the two neutral arrival weights and the positive lowest
column v. Keep both placements of the lower 5 and neutral
marker 4 as coherent alternatives. In the compensated
basis the one-charge generator is H times identity on
the placements. The sign preparation and the transport
rule giving this reduction are in the [proof](EXCHANGE.md).
The one-column test restricts to the equal superposition.
The two-stop detector, phase commands and recoil on that
line are unchanged when insensitive to the placement.
Both homes calculate .16417073283 for the charged line.
Its multiplicity depends on which registers are accessible.

Draw the starting bookings of two independent copies by
reading the positions once. Keep their conjugates separate.
With the active links off, load the two measured bookings
into one contact bank in drawing order. The loading is
a supplied preparation. It transfers both to a common
alphabet with the source record held at home and no
source label on either mark. The two position reports can
remain on file. A persistent tag on either moving charge
changes the test. The payment for two isolated copies
does not include combining their fields.

## Who gets a circuit?

A move takes both marks to another booking by two contacts
each. Name four disjoint bookings 0,1,2,3 in cyclic order,
or three with a common relay per arm. These local indices
are independent of observer names. The [search](circuits.py)
checks contacts and every intermediate vacancy. Four
bookings give 16292 circuits and three give 9781.
For each ordered starting pair 0,1 take the first allowed
completion in survey index order. There are 51636 and
58686 such pairs respectively. For example, the first
four reports are 4,12,33,15. Of 11778 bookings, 8184
can start a four-position test.

The probability of admission sums vᵢ²vⱼ² once per ordered
start. It is .02005136 for four and .02145613 for three.
Count all other attempts as refusals with score zero.
This reads exchange after position selection. No inference
requires that a localized charge retain the energy of the
initial column.

## What do observers count?

Read the two occupied bookings after the last pulse.
For four, score +1 on 02 or 13, −1 on 03 or 12 and
zero on 01 or 23. For three, score +1 on 02, −1 on
12 and zero on 01. The [balanced comparison](EXCHANGE.md)
gives +1/2 and +1 respectively for two identical
placements with the memories, −1/2 and −1 without them.
An occupied-contact phase can reverse the triangle
reading by itself. It cannot change the four-position
score on the specified matching.

For a separate test keep the shared electric energy on
during the pulses. Fix which arm carries 5 on both inputs,
and retain the adjustments to the minimum field at every
destination. For two terminal flows u and v with mean
return m, charge the full bill above the bases

    ‖u+v−2m‖²/12.

The controller thus uses the cross term as well as both
individual prices. Ground changes cancel. Two conjugates
in separate held banks give a constant during a trial.
Every individual price is below .6, so the two-charge
bill is below 2.4 by the triangle inequality. The two
active hops add at most 4b with b = π/64. A reserve of
eight above bases covers these energies including the
two held conjugates. Switching, loading, register resets
and calibration are external. The transverse field
adjustment and the specified cross-term controller are
supplied. This budget does not derive their operation.

Each local clock counts 16 per balanced pulse and 32
per full transfer, with the powered contacts matched
as in the [pulse calculation](pulse.py). Add the diagonal
bill to the simultaneous generator for the entire layer.
The table gives conditional means over admitted starts.
The two separate ground calculations agree to 10⁻¹¹.

| Bookings | Lower arm | With memories | Bypass |
| --- | --- | ---: | ---: |
| Four | First | .33201 | −.32465 |
| Four | Second | .39614 | −.38973 |
| Three | First | .47661 | −.47829 |
| Three | Second | .57546 | −.57610 |

Individual circuits give both signs for each law.
Keeping all refusals multiplies each mean by its
admission probability. For instance the first row gives
+.00666 and −.00651 per attempt. The result uses the
whole specified preparation distribution.

These are numerical means. At fixed preparation the
[voltage allowance](../WORK.md) of 3.73 × 10⁻⁹ per
matrix entry gives at most 16 times that error on the
two-charge bill by expanding the centered form. Over
64 counts the resulting change of any mean score is
at most 2 × 64 times the bill error by the integral
formula for the difference of the propagators. This
is below .000008. The bound covers the voltages alone.
For an independent sampling test on one fixed setting,
2²⁰ trials including refusals give a two-sided
Hoeffding radius below .0032 at one percent risk for a
score in [−1,1]. No such trial count was observed.

## Replay

From the repository root in the model environment

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion
python -B -m "$m.assignment.experiment"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.assignment"
```

The comparison leaves the isolated v4 trees untouched.
The memory operations and collective motion are separate
design choices. Agreement on the charged line imposes no
choice between these exchange laws. A common physical
scale, a free rest line and the particle identification
remain open.
