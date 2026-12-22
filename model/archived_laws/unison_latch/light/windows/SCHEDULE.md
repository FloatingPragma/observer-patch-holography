# Can the three appointments fit in one period?

**2b · Timing a single delivered history.** The smallest common
travel allowance on the proposed shell is **4.64659 radians per
origin period**, rounded up. A budget of 4.65 fits all 191 active
writes, whereas 4.64 misses one. The trial value 1.26 fits none.
This result concerns the information needed for ordered comparisons.
No observer or clock has to travel with it.

[Reader](schedule.py) · [Budgets and critical paths](schedule.json) ·
[Checks](test_schedule.py) · [Ordinary receipts](opening.json.gz)

## Measured and supplied inputs

Take the six unmodified L1 Latch deliveries on openings 202612913
through 202612918. Each receiver, including 8, can read the same
three appointments per home per active write. There are 22,920
pair meetings. Each calculation uses only the layout and the
recorded order in that one history. No matched intervention,
random stream, hidden link, closing value or sign enters the fit.

Use the [normalized icosahedral bearings](../refinement/chart.py).
Assign a home the normalized sum of its three corner directions
and a meeting the normalized sum at the ends of its shared side.
Lift each unit vector $n$ to $(0.995n,\sqrt{1-0.995^2})$ in the
unit three-sphere. Price each leg by shortest angular distance.
This placement supplies a third dimension and a point for each
appointment. It differs from the two-endpoint loop detector.

Assume a synchronized departure from each home at the start of a
write and return by its end. Messages can wait at a meeting. The
two partners must both arrive before either moves on. Processing
there takes zero time. Additional delays for choosing the visits,
sealing and reading instruments lie outside this schedule. Use
one period per active record, conditionally $\pi/(6\ln3)$ in
modular units. The common clock, available interval and meeting
locations are hypotheses. The journals give no subperiod readings.

## Necessary and sufficient budget

With $Q$ units of angular travel available, start each message at
time zero on the angular clock. Process a contact once both local
predecessors have been processed. Give it the larger of the two
predecessor times plus their respective leg lengths, using the
home as the initial predecessor. Add the final return leg at each
home and take the largest result $L$.

Every schedule must respect these lower bounds by induction along
the appointment order. The calculated times attain them by letting
the earlier message wait. Thus **$Q\ge L$ is necessary and
sufficient** for this model. For constant speed $Q$ per period,
divide the assigned times by $Q$ to get fractions of the period.
The [tests](test_schedule.py) check every leg and the matching
longest path independently by simultaneous relaxation and the
spherical cosine law.

The largest requirement occurs on 914 at write 19. Its critical
path starts at home 58, visits contacts 46, 107, 103, 18, 19, 99,
100, 21, 20, 24, 22, 109, 111, 29 and 27, then returns information
to home 24. Without requiring the partners to meet at common
times, all individual itineraries fit in 1.025. This weaker control
loses the requirement that information be available to both parties.

## The fifth write on 914

The full order requires 3.12434 radians, rounded to five decimal
places. Counting only 78→80→40→44→105 gives 1.21575. Home 39's
actual list is 78→77→80. Including appointment 77 raises this path
to 1.54047 before either home leg. An unchanged transfer can still
matter for the order in which information becomes available.

The proposed budget is a conditional communication speed. The
0.63 used for the loop response and its double 1.26 cannot carry
this entire itinerary under these hypotheses. A slower response
in a particular instrument can coexist with faster communication.
Other sites, advance preparation or different clocks could change
the inferred budget. A fit here supplies no measured universal
speed or proper duration.

~~~sh
python -B -m model.candidate_laws.unison_latch.light.windows.schedule
python -B -m pytest -q model/candidate_laws/unison_latch/light/windows/test_schedule.py
~~~
