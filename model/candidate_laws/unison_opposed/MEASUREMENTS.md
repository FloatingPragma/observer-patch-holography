# Which readings distinguish the opposed triplets?

The [law](law.py) runs on the stated Spindle or Loom booking.
The final law remains open. Receivers are homes 0 and 19 on
Level 0, 0 and 79 on Level 1, and 0 and 319 on Level 2. They
read the same history through separate deliveries. Each figure
below counts a comparison once. Overlapping comparisons and
matched bookings do not give independent trials.

## 1 · Substrate

The Collider supplies the ternary repair. Python adds the two
triplets, the current and the meters. The original noisy offers,
mesh and hand service run to consent. A silent left triplet and
a common right triplet start each trial. The latter repeats the
opening load less one on each port, except in a single release
where home 0 alone starts at one. The opening power has a fixed
countercharge. This charge accounting leaves field work open.

The [manifests](manifests.json) give the SHA-256 for each panel
and hand. Each panel keeps the two hands separate.

| Panel | Level 1 seeds | Level 2 seeds | Instrument |
| --- | --- | --- | --- |
| pilot | 63192 | none | Wave, also Level 0 seeds 60191 and 61191 |
| live | 71192, 72192 | 71193, 72193 | Wave from the opening loads |
| pulse | 73192, 74192, 75192 | 73193, 74193, 75193 | Wave from a single release |
| paired | 76192, 77192 | 76193, 77193 | Fringes and powers |
| ordinary | Same as paired | Same as paired | Wave control for the fringe experiment |
| area | 78192, 79192 | 78193, 79193 | Fringes, input determinant and powers |

The first three panels have three arms per hand. The linked arm
uses the current in both directions. The muted arm disables the
extra electric kick. Free waves have neither that kick nor any
rotation from the mesh. The mesh itself runs in every case.
All other panels have the linked arm under both openings.
The two panels on the same bookings check whether changing the
display changes the readings. They count as separate replays.

## 2a · Observer measurements and effective quantum fields

### Does the turn survive the live field?

The [wave reader](wave.py) uses the first resolved pair arriving
at home 0. It also checks the next triplets from measured inputs
and the native turn. Each real detector channel rounds at 10⁻⁶.
An independent quadratic calculation uses three successive
reports from home 0 and its neighbours. The bounds in the
[derivation](THEORY.md) retain all compatible roots.

Level 0 seed 61191 has no active comparisons. Seed 60191 has five
reports and local coverage. Level 1 seed 63192 has full coverage.
The following results exclude all three pilots. For the ten
linked Spindle openings the first pair and the local quadratic
both admit b = 1/2 on every sphere. The Loom versions admit zero.
All 379,218 Spindle comparisons of the next complex values pass.
The local quadratic excludes zero in all 295 windows. Applying
the whole sphere norm equality to home 0 alone fails in all 295.

Only four openings finish the joint echo comparison. On Spindle
the power difference excludes zero in all 218 frames. The first
pair predicts all 207 later frames with no shared calibration
readings. Using the later link phase in place of both phases
fails in 212 frames. Projecting the noisy electric measurement
on the change of power gives the following gains. The errors
give one standard deviation of the supplied additive read noise.
The same home power also predicts the change of the product of
the three incoming link phases after conditioning on the stock.

| Booking | Frames | Linked | Muted |
| --- | ---: | --- | --- |
| L1 72192 | 32 | 1.138 ± 0.129 | 0.142 ± 0.128 |
| L2 73193 | 51 | 0.792 ± 0.424 | −0.218 ± 0.424 |
| L2 74193 | 56 | 1.109 ± 0.402 | 0.121 ± 0.402 |
| L2 75193 | 79 | 1.041 ± 0.340 | 0.039 ± 0.340 |

### What does the free clock see?

The [clock probes](clocks.py) compare a turn between the two
triplets with a change of the native angle. Use both signs of
1/64 radian. Reconstruct the adjacency from echoes. In each
eigenspace use all consecutive triples to bound the cosine of
the frequency. The norm error of a projected mean is at most
the complex port error times the square root of the number of
homes, with 10⁻⁹ numerical allowance. The norm over a repeated
eigenvalue removes dependence on the chosen basis. Separately
forecast the later means from just the first two, with the
centered recurrence and the stated settings. At step j, counting
the first sample as zero, the error factor is at most 2j including
the final reading, by the sine addition formula.

In L1 72192 the opening loads sum to 80. The common mode is
silent. The three complete single releases directly excite it.
Their free Spindle readings all admit π/6. Their Loom readings
admit zero. These free signals repeat the same preparation on
the same graph. The three results cover different durations.
On each Spindle release the rate interval has width below 0.05
in 53 of the 76 groups. The two clock rate intervals are disjoint
in 52 of those groups. Replacing the centered frequency by the
angular frequency fails in all 53.

### Do the charge readings recover the turn independently?

In the paired panel both hands and both openings finish ranging
at all four bookings. The [power calculation](contact.py) uses
only entrance and exit intensities, allowing any relative phase.
For the Spindle opening L2 76193, one common angle must lie
between 0.5235974 and 0.5236000 radian. The fastest measured
advance there is at least 0.8660145 of an adjacent span. The
upper bound from the comparison is √3/2. These bounds concern
the local rotation on the powered contacts.

Of 444,000 individual Spindle exchanges, 421,842 have resolved
entrance power. The power bank resolves 421,014 nonzero transfers.
Each of these separates the center interval from any sum of times
on the [individual hops](INTERVAL.md#could-this-be-a-sum-of-times-on-individual-hops)
in the exact model. The fringes alone exclude zero movement in
403,333. All predictions agree with the power bank within
rounding. The squared prediction has 3,494 negative central
values whose intervals contain zero. The first fringe component
alone fails the interval check in 419,003 exchanges. The two
transverse components divided by the transmission amplitude
fail in 394,976. The Loom setting leaves the total power
undetermined by the fringes.

## 2b · Emergent consensus universe

Two staggered returns calibrate each local display. Each
[watch](../unison_tally/meters.py) records a challenge from
home 0. Half the elapsed count on a return gives range under
the [specified service](../unison_tally/INFERENCE.md). A local
comparison checks home 0 and the three neighbours. Joint
coverage requires all returns and agreement on the transferred
origin. Home 0 uses port zero for a separate local fringe test,
with home 16 on Level 1 and 64 on Level 2.

On each of the three complete Spindle single releases the linked
signal reaches every home. Of the 74 homes with a unique shortest
path at range at least two, 60 give a resolved leading response.
The farthest is at range 12. The leading power agrees with the
prediction at all 74. No earlier signal exceeds the rounding
bound. This measures a front on the supplied contacts.

The two fringe reports added together fail the interval test
on 208,139 of 222,000 Spindle seams in the paired panel.
The matched ordinary run checks the determinant explanation
on the law. In the area panel a dedicated instrument reads
the incoming product on the same release. The name refers to
the determinant in the calculation. It measures no physical
surface area.

L1 79192 and L2 78193 finish ranging. Both openings contribute.
The [corrected interval](mixed.py) agrees with the withheld
bank on all 63,840 Spindle seams. It resolves a nonzero net
advance in 55,540. The uncorrected rule fails on 56,855.
Adding individual lengths differs from timing the total center
on 53,618. There are 497 negative central predictions of squared
motion with intervals containing zero.

Using just a comparison with the determinant threshold selects
the sum in 26,719 cases and the difference in 28,901, leaving
8,220 ties. In 52,569 cases the two predicted ranges are disjoint
and a decision is available. The retained ranges always include
an outcome compatible with the measured powers. Across all four
bookings the local port gives 256 comparisons with 11 ties.
With Loom the corrected equality holds using the measured total
power, while summing the fringes alone fails on 57,955 seams.

These are simultaneous predictions of a withheld detector
under a specified law. They do not predict the continuing
identity of a body. The [proof](INTERVAL.md) names the
assumptions that give an interval to each contact.

## Replay

From the repository root set the two paths below. Use a fresh
destination. The Large Defect Collider checkout must be clean
at 5e1371f8276a9b01989c3dbc855c178da660f31d. The recorded
build uses Python 3.13 and NumPy 2.3.5 with one numerical thread.

~~~sh
p=model.candidate_laws.unison_opposed
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B -W error -m "$p.law" "$output" "$collider"
python -B -W error -m "$p.read" "$output"
python -B -W error -m pytest -q model/candidate_laws/unison_opposed
~~~

Both commands also accept panel names after the paths. Reading
the paired panel requires the ordinary control. The generator
checks a Python replay with reversed disjoint exchanges.
The comparison also checks matrix formulas for the two triplets
before using a common arithmetic order for the mesh. The
[reader](read.py) checks file hashes, delivery receipts and both
receivers' results. A different manifest identifies a separate
replay. Each panel report is written beside its two manifests.
