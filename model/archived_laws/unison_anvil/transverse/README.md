# Weighing a charge at two other homes

Home 87 records a turn at mark 1073. Its clock and both
impact pressures are hidden from the scale. Three partner
exchanges later, home 81 reads an impulse of 1.030087 and
a gain of 0.501124 at its mark 1109. Home 26 then reads
−0.438513 and the same gain at mark 1013. Those two reports
give the charge a weight of **0.433009 to 0.433019** and
the instrument a reserve of **0.999996 to 1.000003**.
The withheld phases at 87 give 0.432994 to 0.433035.
The marks belong to separate clocks.

This is **Unison Anvil transverse** with the Spindle hand,
steering on, Level 2 seed 132193. The
[receipts](results.json) give counts per booking, the
SHA-256 of each run manifest and one such example per
transverse setting. The final law
remains open. Spindle remains the reference law and Loom
its control.

The weight is in meter units. The [source split](../../unison_aperture/THEORY.md)
sets it at √3/4 with Spindle and 1/2 with Loom. Neither
number enters the remote scale. Its success tests the
transfer of a specified invariant. There is no electron
identification or conversion to laboratory units.

## 1 · Substrate

The [corner experiment](../corner/README.md) relates
the direction of a probe to where a charge lands. A
short memory also accounts for it. To compare that
direction with an independent response, change one
operation. At each partner exchange reverse the whole
recoil in the frame of the sum. The corner control
reverses only the component along the shared guide.
Keep the same meters. At equal reserves the change passes
the whole recoil to the other instrument. A later exchange
can now read another component.

The [plan](PLAN.md) lists the pilot and test bookings.
There are 24 fresh releases across the two laws, two hands
and both steering settings. Level 1 seeds 132192 and
133192 settle after 15 and 23 passes. Level 2 seed
132193 settles after 42. Every release agrees with
its Python replay. Each ternary pass also agrees
under a second legal order. Both receiving homes
recover the same reports.

## 2a · Observer measurements and effective quantum fields

### Do the clocks predict a transverse impulse?

Calibrate on 198 two-bend comparisons in the two
steering-disabled Spindle pilots of this law. With the
two phases at a fresh turn, predict the two impact
pressures and the later partner impulse and work. The
[calculation](THEORY.md) includes rounding, residual
motion and a rival with reversed transverse sign.

Of 4,248 single turns, 275 meet the preparation and
partner conditions. The clocks and guide readings
resolve 165 forecasts. All four readings agree on each.
For 108 forecasts the impulse interval separates from
the axial rival. All 108 exclude both rivals. On the
axial control 61 forecasts resolve and 37 distinguish
the directions. All 37 favor the axial rule. Applying
the older corner calibration separately gives the same
counts. The two laws expose different samples.

### Does the remote scale recover the weight?

The [scale](scale.py) follows recoil through the
reported appointments until another impact, emission
or uncertain reserve prevents the comparison. A
quiet receiving home reads one signed component and
the work. Two distinct nonzero magnitudes from two
other homes fix the incident and departing pressures.
Their common work fixes both the reserve and weight.

| Hand and steering | Source turns | Remote weights | Source clocks available | Later impulses and work checked |
| --- | ---: | ---: | ---: | ---: |
| Spindle on | 256 | 136 | 72 | 687 |
| Spindle off | 244 | 141 | 76 | 680 |
| Loom on | 278 | 155 | 109 | 1,028 |
| Loom off | 277 | 148 | 108 | 1,013 |

Of 1,055 prepared turns, 475 lacked a qualifying pair.
Take the first pair on each of the other 580. All agree
with the hidden impact pressures. The [independent
arithmetic check](audit.py) finds a simultaneous solution
at the declared reserve and split for every pair chosen.
Each inverse weight interval excludes the other hand's
split. All 6,923 possible pairs resolve, counting multiple
pairs on a path. On the axial control 657 of 939 source
turns lack a pair. The other 282 fail at common work.
All 1,266 possible pairs there fail this check.

The source clocks resolve 365 of the 580. Every clock
weight agrees, and dividing twice the signal phase by the
remote weight agrees with both the probe interval and the
guide interval. There is no such clock check on the other
215. All 3,408 subsequent reports to quiet recipients
agree on signed impulse and work, including 2,270 nonzero
impulses. These are overlapping comparisons.

### Do matching weights identify the same turn?

No. In a separate [check](ambiguity.py), take only the
580 resolved turns. Without the hand labels, two weights
suffice to meet every individual interval and one cannot.
The common intervals for the two groups are 0.4330119
to 0.4330138 and 0.4999988 to 0.5000008, rounded out.
Restoring the labels gives all 277 Spindle readings in
the first group and all 303 Loom readings in the second.
These are two preparations of an instrument.

Now deliberately pair a report from one turn with a
report from a different turn in the same release. Keep
distinct receiving homes and unequal impulse magnitudes
in recorded counts. Of 84,677 crossed pairs, 82 admit
common work. All 82 also admit the correct hand's weight
and unit reserve, despite coming from different source
homes. The route evidence matters for attribution.

## 2b · Emergent consensus universe

### How many response directions are needed?

In an additional analysis, take three consecutive
transfers into quiet receivers at four distinct homes.
The [route test](rank.py) distinguishes equal and
opposite cyclic choices at the middle homes. Equal
choices predict that the last impulse reverses the
first. All 1,071 such comparisons agree.

For opposite choices let all six entries of a common
symmetric quadratic form and the rest reserve vary.
The [fit](metric.py) on 220 Spindle pilot triples
bounds every eigenvalue from below by 0.99997.
All 967 fresh triples give the predicted positive work
at each of their three receiving homes. On the axial
control the fit misses every one of the 249 positive
predictions. The other 516 include zero.

Count each directed route separately in each release.
The same route can recur across steering settings.
In 29 cases with opposite choices, at least three
different source turns reach the same three receivers.
In 23 cases their impulse rows force rank three. All 23
pass the common positive work check. Six leave the rank
unresolved. One axial control route also
gives rank three, but its work changes along the route.
The [results](metric.json) retain that counterexample.

This excludes a fixed two-component linear response
with zero baseline for those rank-three rows. A local
memory of three signed readings can give the same
observations. The transfer law, quiet preparations,
orthogonal channels and a guided clock are part of
the interpretation. This establishes no distance off the
guides, independent proper time, gravitational response,
spin or exchange statistics.

## Replay

Follow the [parent setup](../README.md#replay) for
Python 3.13, NumPy 2.3.5 and the pinned Collider, and
first generate the older [corner calibration](../corner/README.md#replay).
Set `corner_old` to that experiment's `old` directory,
`ldc` to the clean Collider checkout and `output` to a
fresh directory. From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
module=model.candidate_laws.unison_anvil.transverse
python -B -W error -m "$module.law" "$output" "$ldc"
python -B -W error -m "$module.release" "$output" "$ldc"
python -B -W error -m "$module.report" "$corner_old" "$output" "$output/events.json"
python -B -W error -m "$module.audit" "$output/events.json" "$output/results.json"
python -B -W error -m "$module.ambiguity" "$output/events.json"
python -B -W error -m "$module.rank" "$output" "$output/routes.json"
python -B -W error -m "$module.metric" "$output/routes.json" "$output/metric.json"
```

The Collider executes ternary service. Python runs
the hands, instruments, delivery and analysis. Compare
the manifest hashes before comparing floating summaries.
Preserve a different receipt as a separate replay.

A separate macOS arm64 replay with Python 3.13.7 and
NumPy 2.3.5 also resolves 580 remote weights and all
3,408 later checks agree. At Level 2 seed 132193 with
the Spindle hand and steering off, the source clocks
resolve on 50 of 96 weighed turns. The original release
has 49 on that booking. Across all bookings the replay
therefore has 366 clock checks. All agree with the scale.
The Spindle manifest SHA-256 for that booking is
`0dc9c2ed78e06fa6b3496ad7e77f1943be8846a42bdc8c3d52e6aa3bb141e8e6`.
