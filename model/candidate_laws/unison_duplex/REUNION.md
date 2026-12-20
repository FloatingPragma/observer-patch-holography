# What does the returning clock read?

**Home 95 records nine signal spans. The clock it sees again
records three.** This result concerns Unison Duplex with
the Spindle hand at Level 2 seed 81193. The [release](README.md)
uses the ordinary opening. The final law remains open.

## 2a · Observer measurements and effective quantum fields

Home 95 first sees the signal from home 94 complete a standing
cycle between marks 1362 and 1368. Its own calibration gives
two marks per adjacent span. The coherent reading changes by
a factor of −i within rounding error over the three spans.
The same home sees the signal again at marks 1380 and 1398.
The [current readings](CLOCK.md) give the sequence of homes

    95  92  81  83  83  83  83  81  92  95.

The clock reaches an echo range of three and comes back.
Remove the measured transport phases from the comparison
of the two endpoint readings. The result is within 0.000002
of −i. Among zero, one, two and three standing cycles,
only one gives that phase. The elapsed time at home could
accommodate three. The intervening coherent readings are
withheld. Six transfers and three waits give a separate
check of the reading.

### How the receiver selects and compares events

The [reader](reunion.py) does not take a turn angle, hand
name or period. Use the electric currents to follow the
centers and identify maxima with no returns still out.
At such a maximum, require total measured power consistent
with one. Any return from another signal would add at
least a quarter. Thus the coherent meter reads the traveling
amplitude alone. Exclude the unmarked opening.

For each track at a home take consecutive such observations
there, with at least one move between them. The track may
have crossed that home between observations. There are two
separate calibrations.

* Use the first earlier isolated standing cycle of that
  signal at this home.
* Use the first earlier isolated standing cycle of another
  signal at this home.

Take successive full concentrations at the same home with
both endpoints clean. Any move would have produced an
intervening full concentration elsewhere. The calibration
must finish strictly before departure. Use that home's
display difference divided by the separation of its two
reference echoes. This gives the period P for the calibration
and the duration D for the excursion. Neither uses a clock
at a different home.

Let C be final amplitude times conjugate initial amplitude
for the calibration. For the excursion do the same, then
multiply by the conjugate of the product of transports on
the actual moves. Call the result V. For every integer
j from zero through floor(D/P), test

    V = Cʲ.

This assumes complete periods between full concentrations,
the same rest comparison and a carried count between zero
and D. Search the whole interval before consulting the number
of moves. Keep every surviving jP. A clock advancing at the
home phase rate throughout would also require

    Vᴾ = Cᴰ,

whatever root of C governs one span. A failure excludes
all such roots. Agreement need not choose one.

Each complex meter has error at most Z = √2 × 0.5001 × 10⁻⁶.
A product of k measured unit factors has error bounded by
B(k) = (1+Z)ᵏ−1, with 10⁻¹⁰ added for arithmetic. Use
B(D+2) + B(2j) in the first test and B(P(D+2)) + B(2D)
in the second. Even the error budget may therefore use D
in place of the number of transfers. Count a duration as
unique only if one candidate remains.

## 2b · Emergent consensus universe

Home 0 and the last home recover the same comparisons.
Here are all ordinary releases with complete ranging.
The last column counts unique **positive** durations that
also exclude continuous advance. Trips can overlap and the
two calibrations can use the same trip.

| Hand and seed | Earlier signal | No calibration | Tested | Unique | Unique positive | Both tests |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Spindle 63192 | Same | 39 | 7 | 6 | 1 | 1 |
| Spindle 81193 | Same | 357 | 54 | 36 | 18 | 14 |
| Spindle 93193 | Same | 293 | 45 | 35 | 24 | 22 |
| Spindle 63192 | Other | 44 | 2 | 2 | 0 | 0 |
| Spindle 81193 | Other | 348 | 63 | 45 | 35 | 26 |
| Spindle 93193 | Other | 300 | 38 | 32 | 20 | 20 |
| Loom 63192 | Same | 49 | 11 | 0 | 0 | 0 |
| Loom 81193 | Same | 440 | 113 | 0 | 0 | 0 |
| Loom 93193 | Same | 370 | 92 | 0 | 0 | 0 |
| Loom 63192 | Other | 54 | 6 | 0 | 0 | 0 |
| Loom 81193 | Other | 420 | 133 | 0 | 0 | 0 |
| Loom 93193 | Other | 381 | 81 | 0 | 0 | 0 |

All tested intervals admit D less the number of moves.
Loom has a constant phase after each complete cycle. It
leaves every duration ambiguous here. On Spindle four
cycles repeat the phase. The independent single launches
also have missing calibrations. On Spindle only eleven
excursions have a prior calibration, all on Level 2.
Ten have a unique duration and seven meet both tests.

For the greatest echo range R reached from the home, every
unique duration τ satisfies

    τ² + 4R² ≤ D².

The bound follows because the moves must cover at least
twice the range and the waits account for the carried time.
This checks the interpretation using the supplied reciprocal
signal service. It does not derive that service, a universal
proper clock or any particular metric from the parent repair.
The [electric test](ELECTRIC.md) asks whether the changing
field gives an independent measure of inertia.
