# Can an impulse and a store weigh the same charge?

**On a prepared guide an added lower costs 1/24 of a phase unit above
ordinary loading.** The observers recover the same energy from the
response to two impulses without using the store prices. The charged
signal carries the spatial doublet of the [five frames](../charged_ring/SPIN.md).
Its motion predicts four spin-dependent detector rates in a separate
experiment.

**The price depends on an internal electric contact.** Doubling the
internal cable doubles the inferred energy. A background on that cable
can reverse the sign of the recoil reading with identical outer charge
and moving frequencies. These readings identify an excitation of the
specified guide. They do not identify the electron or fix a laboratory
mass.

| Comparison | Reading on the guide with one internal edge |
|---|---|
| Extra lower, hole, relative to the filled reference | Charge −1, +1 |
| Two moving launches, numerical allowance only | Energy .041666662 to .041666671 |
| Store A to guide | 5.37905565 paid against a mean ordinary price of 5.33738898 |
| Guide to store B | 5.21238898 returned against a mean ordinary return of 5.25405565 |
| Separate recoil clock, simulated 99% interval | .041562 to .041773 for the extra lower |
| Current after an impulse, simulated 99% interval | Energy .03174 to .05144, inertia .05142 to .08333 |
| Two reversed turn orders against one another | Reference +1, extra −1, hole −1 |
| Exchange two aligned packets against idle | −1 in the prepared alternating sector |
| Spin difference on the exposed guide, simulated 99% interval | Normalized squared frequency difference 1.9880 to 2.0094 |

The [work comparison](WORK.md) derives the cable dependence and prices
a reversible transfer. The [detector calculation](READINGS.md) gives
the dispersion, signed recoil, inertia and withheld spin test. The
[Lean checks](Reading.lean) cover the stated scalar identities.

## Who compares which records?

Store observers A and B label the release and the return of a lower.
Each of 64 patch observers reads the outward cut enclosing its inlet
and tip. The observer at patch (0,0,0) collects the matched detector
reports. These triples label bookings on three cyclic lists of four.
They assign no laboratory coordinates. The apparatus can recombine
paths before recording a load or a sign. Measurements of a path
during propagation belong to a different experiment.

A and the collecting observer each use a separate neutral v4 contact.
Starting with the upper at the sender, the receiver probabilities at
zero through four contact intervals are 0, 1/2, 1, 1/2, 0. Each pair
of intervals gives a certain change of end. The clock record counts
these changes, with a final half interval identified by the release
protocol. The apparatus supplies the matching of each interval to
the guide and between observers. This calibration assumes no missing
intervals. The two probabilities at odd counts alone cannot identify
the count. A phase unit is a radian per matched interval. The
[v4 work convention](../../CELL.md) gives six work units per phase
unit. Inertia uses one chart step as the length unit.

## Which parts come from the registered release?

The [source](tree.py) uses the strict opening, native current and
integer electric prices. The [independent check](test_source.py)
reconstructs the fields by the [v4 sector](../../dynamics.py) on
the actual tree with the keeper held outside. It checks every
destination for the lower, upper and a colour. The neutral work and
clock comparisons use the registered two-owner release directly.

The [guide](contacts.py) changes the release. It couples coherent
endpoint exchanges simultaneously, including directed bookings across
many tree edges. The degree bound on the tree gives no locality proof
for this operation. The three port axes, equal contact strengths,
route registers, common phases, preparation and readout apparatus
are supplied. A phase around a loop of bookings requires an additional
control. An ordinary phase on each tree edge cannot produce it.

These are finite calculations on declared instruments. No archived
sample, cosmological age or target electron ratio enters. The tests
establish neither a source for the apparatus in the [registered
law](../../SPEC.md) nor preservation of all other OPH predictions.
They give no OpenWave assessment.

## Replay

From the repository root with the [model dependencies](../../../../requirements.txt)
installed, print the records and run the checks.

    m=model.candidate_laws.reciprocal_seam_v4.research.internal_charge
    python -B -W error -m "$m"
    python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
    lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/internal_charge/Reading.lean

The replay prints all range trials, the two store bills, the cable
controls, simulated hits and fitted intervals. Random samples use
seed 311. Each 99% statement applies to its own family of binary
measurements. The numerical allowance of 10⁻¹⁰ per computed probability
is a tolerance. It gives no proof of floating point accuracy.
