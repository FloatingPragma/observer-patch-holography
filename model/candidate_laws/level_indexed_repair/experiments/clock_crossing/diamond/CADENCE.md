# How often did the other observer take a reading?

**Level-Indexed Repair v0.1 · 2a and 2b.** A reader gets four
integer counts from four intervals with a common starting event.
The algorithm sees no station address, date, pace or distance.
On the bounded Level 202 records it recovered the sampling
interval in 331 of 360 cases and declined 29. This measures
spacing in closes. It leaves the duration of a close open.

## Invert the count

Take the [regular full-turn chart](VOLUME.md). When the span t
is at least r+a, the boundary-corrected sum is

    Y(t) = 6t³ − 12tQ + 2J,
    Q = a²+ab+b²,    J = a³+b³+(a+b)³,    r = a+b,    a ≥ b ≥ 0.

For four equally spaced samples with unknown positive integer
step h, the third forward difference is 36h³. The first second
difference is 36h²(t+h). These determine h and t. The first
difference gives Q and one value gives J. As J=3rQ−r³, the
radius is unique between √Q and √(4Q/3), where the function
decreases strictly except for its stationary endpoint. When
Q=0 this interval is a single point. Use a+b=r and
a−b=√(4Q−3r²) to recover both components. Reject any failed
integer or regime check.

Predict the next Y at t+4h. At that event predict the last
known centre close and the first centre close reporting the
event as t+4h−r and t+4h+r, relative to the start. The
[reader](cadence.py) uses a separate walk of the centre's ticket
cuts for the return. The starting event determines which cuts
belong to each interval. Equal spacing is a test preparation.
The inverse does not prove that the sampling law must be uniform.

## What happened on settled records

Use the [archived mount on each opening](../../interval_clock/README.md).
Start at its centre's third close. For every other lane-0 station
at two-contact distance r from 1 to 4, take starting spans 2r and
2r+1 and spacings 1, 2 and 3. Change the offsets to 0,h,2h+1,3h+1
for the uneven control. The same records supply many intervals.

| Opening | Accepted / asked | Correct start, pace and sector | Both brackets correct / visible | Fifth Y correct / accepted |
| --- | ---: | ---: | ---: | ---: |
| Complete Level 4 | 154/360 | 154 | 154/154 | 107/154 |
| Bounded 202 | 331/360 | 331 | 294/294 | 271/331 |
| Complete Level 3 | 60/360 | 60 | 60/60 | 27/60 |
| Level 3, two units | 0/360 | 0 | — | — |
| Complete Level 2 | 0/414 | 0 | — | — |

The 37 unscored returns extend beyond the available cuts. Of
1,854 attempts, 1,309 were declined. The 545 accepted answers all
recover the sampling schedule, yet **140 miss the fifth volume**.
For example at Level 4, station 60 with t=8 and h=1 gives 8,322
where the prediction is 8,320. The analytic reader accepts none
of the 1,854 uneven controls. Using uncorrected sums in the same
inverse accepts only six cases on each of the first three openings.

## Give the reader the actual contact layout

This follow-up uses the centre's roster and the same records
after seeing the failures above. For every candidate destination
within four two-contact steps, tabulate the graph prediction from
[the interval test](README.md) at every t>r and h≥1 with t+4h≤21.
Index the possible answers by the first four values. An answer
for the dates needs agreement on t,h,r. The fifth value can
still be tied. Compare with a separate table of uncorrected sums.

| Opening | Corrected dates | Fifth sum unique | Right | Plain dates | Fifth sum unique | Right |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 4 | 347 | 235 | 203 | 350 | 223 | 198 |
| Bounded 202 | 333 | 254 | 249 | 337 | 312 | 279 |
| Level 3 | 238 | 132 | 104 | 249 | 207 | 158 |
| Level 3, two units | 0 | 0 | 0 | 0 | 0 | 0 |
| Level 2 | 332 | 271 | 240 | 355 | 309 | 269 |

Every date returned here agrees with the preparation. All
remaining inputs have no matching entry. None of the uneven
controls matches. More dates can be recovered with the actual
layout, even at Level 2, but the fifth forecasts still fail.
These are finite comparisons against two specific menus.
An independently transported clock would have to distinguish
[competing interval assignments](VOLUME.md) on the same path.
