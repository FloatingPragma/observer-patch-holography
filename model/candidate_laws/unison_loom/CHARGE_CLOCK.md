# Can observers compare a moving charge with the field clock?

**2a · Yes for the first local write.** In Unison Loom, homes
0 and 319 compare 207 signs carried by surviving charges on
four settled 320-home spheres. The phase per moving write lies
in **[0.142, 1.096] radians** on the first turn. Independently,
two electric copies and the next loop reports put the field
interval in **[0.139, 0.374]** in the [action units](ACTION.md)
under the calibration below. Both tests allow Loom's settings.
The hand test needs no field interval and the interval test
uses no sign values.

**2b · The hand can time a write. It cannot say which part
of that write took time.** The same turn fits a hand carried
by a single. No observed frequency difference identifies a
rest energy. The [lone charge](ELECTRIC_TRACK.md) alone gives
too few signs in the checked window to exclude zero phase.
These are simulated detector readings. The final law remains open.

[Hand calculation](charge_clock.py) · [Field calculation](launch_interval.py)
· [Checks](test_charge_clock.py) · [Two responses](PRODUCT_CLOCK.md)
· [Field work](TRACK_WORK.md)

## 1 · What crosses a contact?

Read the [eight existing settlements](manifest.json), with LF
manifest SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The receivers are 0 and 79 on L1 and 0 and 319 on L2. They
check the active deliveries, paired transaction words, trigger
masks and stop. A home counts its three appointments as one
active write. The receivers compare those labels after delivery.
An event in a shared contact is identified by its two homes,
write and local slots. No duration is assigned to a relay,
receipt or simulation step.

Start a hand at each opening address. Follow the [recorded
swaps](law.py) in appointment order. Subtract one from the
load. An odd exchange with a single carries both the hand
and its deviation \(q=\pm1\) to the partner. A strict repair
changes both deviations to zero and leaves the hands in place.
A hand attached to zero then stays attached to zero through
every further contact, even if it swaps. These cases exhaust
the possible changes. Thus matching **nonzero** deviations at
the start and carried endpoint certify survival of the same
deviation throughout the write. This test needs neither hidden
identities nor a rule for breaking ties between equal charges.

Every crossing triggers both ends. A surviving charge whose
hand fires must have crossed. A hand that has been silent
since reset stayed at its origin until the firing write.
Every firing ends that hand reading and resets the apparatus.
A charge path can span many such readings. There is no
uninterrupted hand phase over those resets.

## 2a · The first common comparison

Use the first write of each preparation. The hand starts at
the reset, accumulates phase at its origin, crosses zero or
more links and is tested at its final home. The field receives
the impulses from those same appointments. Read the field
turn at the next opening, before any second kick.

### Hand

The first opening differences set the links directly.
Use the [sign law](CLOCK_FIT.md) with one free angle
\(\theta\) per class and analyzer set by the final home.
The [hand reader](clock_fit.py) gives one probability
\(p_j=A_j+\Re(B_j e^{-i\theta})\) per firing. For the
207 surviving charges, the matrix with columns \(\Re B,\Im B\)
has smaller singular value 3.115. Hence the conditional means
identify the angle modulo a turn. In the actual records 60
of the 207 signs are positive. All 623 first signs enter one
of the three disjoint groups below.

| L2 hand at opening | Signs | Best radians | Log gain over zero |
|---|---:|---:|---:|
| Surviving vacancy | 105 | 0.648 | 7.41 |
| Surviving double | 102 | 0.585 | 4.41 |
| Both surviving kinds together | 207 | 0.620 | 11.82 |
| Initially single | 302 | 0.626 | 20.53 |
| Lost during this write | 114 | 0.452 | 3.46 |

The gain uses the [frozen L1 prediction](clock_fit.json)
of 0.525344 radians. The threshold is 6.908 nats.
The double alone and the loss group are inconclusive.
Removing L2-6093 leaves 156 survivors with gain 9.41.
On L1 the 57 survivors give only 0.53 against zero using
the uniform mixture over the angular grid.

### Field

Keep the first contrast calibration, initial zero electric
reading in the conditional mean, port assignment, central
source unit and force law. Allow any common positive kick
\(b\) and a turn \(0\le d\le8\) on this first interval.
A single factor on both terms of the [action](PRODUCT_CLOCK.md)
gives \(h=\sqrt{bd}\). It may be unknown. Independent weights
on those terms would leave h arbitrary.

Use the signed seam transfers j and the central component g
of the first potential gradient from the measured contrasts.
Let x average the first closing and the mean of the next
two opening reports. The [meter model](BALANCE.md) gives
independent errors of variance \(3/2\) per seam in x.
The kick estimate and its standard error are
\[
  \hat b=g^T(j-x)/\|g\|^2,\qquad s_b=\sqrt{3/2}/\|g\|.
\]
For L2 these give \(0.30188\pm0.02341\). Order the rings
by their recorded orientation C. With z the initial link
angles, the second doublet reports y have mean real after
multiplication by \(e^{iP/2}\), where
\[
 P=C^Tz+d C^T j-bd C^T g .
\]
This follows from the [doublet determinant](DRIFT_TEST.md).
Each real height can be different, zero or negative.

Choose a direction using the predicted second doublet
\(\mu\) at the reference settings, from the first contrasts
and transfers alone. For each trial form
\[
 a=\Im(\mu e^{iP/2}),\qquad
 Z=a^T\Im(y e^{iP/2})/(\sqrt3\|a\|).
\]
At the true b and d, Z is standard normal independently of
the kick error, conditional on the contrasts and transactions.
No cancellation of errors between adjacent rings is needed.
The noise here is in their separate loop reports. Set Z to
zero for a direction of norm below \(10^{-12}\).
Keep the trials with
\[
  ((\hat b-b)/s_b)^2+Z^2\le -2\log(0.001).
\]
The two-degree chi-square calibration is conservative for
a vanishing direction. The heights in the prediction select
a filter. They never substitute for the measured y.

| First interval | Rings | Kick b | Turn d | Field h | Moving radians per field unit |
|---|---:|---:|---:|---:|---:|
| L2 | 648 | 0.225–0.389 | 0.063–0.444 | 0.139–0.374 | 0.382–7.879 |
| L2 without 6093 | 486 | 0.228–0.389 | 0.094–0.538 | 0.167–0.410 | 0.218–7.197 |
| L1 | 168 | 0.208–0.522 | 0.055–0.798 | 0.143–0.494 | zero allowed |

These are outer ranges. The last column divides the surviving
hand angle on one turn by h. Repeated turns and larger d remain
outside the comparison. The first interval needs no assumption
of constant response at later ages. Neither receiver has to
infer the other receiver's proper time from these pooled numbers.

## Does a moving hand count time or contacts?

For later signs use a stronger assumption, the calibrated
[link replay](READER.md). Hold out all sign outcomes. On
the first 24 writes of L2, 1,908 hands follow a charge
through the firing write without losing it. A common turn
per write has best value 0.510 radians and outer interval
[0.371, 0.647]. The 3,044 initially single hands give
0.527 and [0.500, 0.555]. For a phase diagnostic on this
branch the charged rate minus the single rate therefore
lies in [−0.184, 0.146] radians per write. This bound
contains zero. It assumes the same increment in quiet
and firing writes within each group.

Free two angles in each of two comparisons.

* **Waiting.** Let the total phase be \(\gamma+k\rho\),
  with \(\gamma\) on the firing write and \(\rho\) on
  each of k preceding quiet writes since reset. Of the
  1,908 survivors, 245 waited one to four writes.
* **Crossings.** Use only survivors with no previous
  quiet write. Give the first crossing phase \(\gamma\)
  and each additional one phase \(\rho\). Here k is the
  number of additional crossings. Of the 1,663 hands,
  617 made between two and six crossings.

For each restriction below subtract an upper bound on the
best restricted log likelihood from the L1 forecast's log
likelihood. A lower bound above 6.908 excludes that restriction
over the whole turn. A smaller value is inconclusive.

| L2 through write | Waiting test, no firing phase | Waiting test, no quiet phase | Crossings test, equal turn per crossing |
|---|---:|---:|---:|
| 24 | 63.16 | 7.69 | 20.09 |
| 24 without 6093 | 47.21 | 5.66 | 16.61 |
| 60 or stop | 80.58 | 9.16 | 25.39 |
| 60 or stop without 6093 | 59.65 | 4.95 | 20.65 |

For the first 24, the waiting test allows a firing angle
of 0.337–0.694 and quiet angle of 0.018–0.939. A common
turn remains possible. The evidence of quiet accumulation
depends on the longest history. The crossings test allows
zero additional angle after the first crossing. The
constant per-crossing model fails even with its angle
free. The calculations condition on the appointment
rotations and carriage in every case.

**Coverage and numerical checks.** Use the [sign likelihood
bound](CLOCK_FIT.md#coverage-and-resolution) with 7,200 cells
for one rate. For two angles, cover the torus with
\(512^2\) squares of half-width \(r=\pi/512\).
At a centre let p be a row's observed-sign probability,
p′ its derivative with respect to the total phase, and
\(s=\max(p,0.001)\). Tangency of log at s and the
second derivative bound \(|B|\) on p give a log upper bound
\[
  \sum(\log s+p/s-1)
   +r\left(\left|\sum p'/s\right|+
            \left|\sum k p'/s\right|\right)
   +\frac{r^2}{2}\sum(1+k)^2|B|/s.
\]
At the tested parameters the expected forecast likelihood
divided by their likelihood is at most one. A union bound
at 0.001 each covers the three launch panels with six sets
each and four duration panels with up to seven sets each
at nominal family coverage of at least 95%. This allowance
is for the named comparisons. The archive has been explored
and the intervals give no protection against all earlier
or future searches.

For the field, start with the kick range allowed by the
electric term alone and 128 equal drift bins. Split both
coordinates up to eight times. Take the midpoint and
half-width of the intervals for d and \(bd\) separately.
The phase half-width w is bounded by the sum of those
half-widths times \(|C^Tj|\) and \(|C^Tg|\), respectively.
The denominator norm changes by at most
\(\|w|\mu|\|/2\). Each numerator term is
\(\Re(\mu\bar y-\mu y e^{iP})/2\). Bound its change by
\(|\mu y|w/2\), or sum the linear terms first and add
\(\sum|\mu y|w^2/4\). Keep every undecided rectangle.
The enclosures use floating point with score allowances
of \(10^{-8}\). The [checks](test_charge_clock.py) compare
direct points, a finer hand grid and other matrix and
appointment implementations.

For the additional 60-write comparison, the serial port
and eigenvalue calculation agrees with the sign predictions
to \(10^{-5}\) per probability on the tested alternative,
and to \(10^{-10}\) through 24. This is a numerical check.
The [full late replay](ACTION.md#work-and-stability) loses
agreement. The first 24 contain no firing of a surviving
lone minority. Through 60 there are 62. Their fitted turn
is 0.298, with zero still allowed. Extending the same
calculation unchecked to 165 could create a false signal.

## 2b · What could the charge itself time?

The [law](law.py) applies the hand rotation before any
crossing. It is scalar on each of the two blocks. Every
pulse and transport preserves both blocks. Therefore one
can move the rotation along that hand's path or split it
among contacts with the same total angle. Commutation
carries it to the same final analyser. Neither the
transactions nor the field depend on the result. Coupling
the sign draws and resetting after each firing gives
identical delivered reports by induction. Even perfect
sign probabilities cannot distinguish those allocations.

Observers can compare a nonzero phase on a transported
hand with a nonzero field interval. A clock specific to
the charge, motion through a measured distance and the
elapsed proper time of that motion require further evidence.
One distinguishing reading would compare a second clock
between the same departure and arrival with a separate
reading at an intermediate crossing. A rest-energy claim
would also have to distinguish the charged phase from
the common apparatus turn or close the [independent work
balance](TRACK_WORK.md). The present test identifies no
electron.

~~~sh
python -B -m model.candidate_laws.unison_loom.charge_clock
python -B -m pytest -q model/candidate_laws/unison_loom/test_charge_clock.py
~~~
