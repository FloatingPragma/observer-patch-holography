# Does a travelling clock locate a body?

**Home 1 can read an answer from the opposite patch in two writes.**
The earlier radar interpretation needs over 2.7753 periods. The
[four switch settings](ROUND.md) test the timing with one clock,
independently of any assumption about a particle trajectory.
That comparison follows a [released history](RELEASE.md) which
first exposed the problem on three consecutive closes.

In the [local feedback experiment](../local_reply/README.md) the
reply depends on 12's own committed word. No intermediate offers
are controlled. A separate [clock loop](../local_reply/LOOP.md)
tests whether fixed offsets can explain three return times.

## What an observer can compare

| Question | Evidence on complete L0 spheres | Scope |
|---|---|---|
| 1 · Does the hand reach a detector without reset? | [Path proof](PHASE.md) and [two terminal signs](MEETING.md) on 96 earlier histories | The ordered shared prefix predicts signs conditional on the recorded transfers. |
| 2a · Does it keep turning? | [Ordinary gap signs](GAP.md) and [controlled rate comparison](RATE.md) | Continued rotation is favoured. The ordinary one-turn comparisons disagree. |
| 2a · Is the change a clock shift? | [Both hands](PAIRED.md) respond to one detour. [Crossing the cut](FAR_PHASE.md) changes the phase weight by one. | Opposed preparations separate that phase from the internal clock rotation. |
| 2b · Is that rotation proper time? | [Round trips](TRAVEL.md) and [angular bounds](PATCH.md) | A six-write return loses less than 0.0081 nominal periods under the matched calibration. The unit-lapse interpretation fails. |
| 2a · Could a reflected phase hide a four-period change? | [Two frequencies on the same hand](DUAL.md) | On the six-write trip the calibrated electric comparison bounds the difference by 0.004993 periods in the six-period window. |
| 2b · Can a different interior work? | [Conditional construction](CAP.md) and [released counterexample](RELEASE.md) | Forced paths fit the controlled timing. The same rule for locating each close fails on release if two writes allow two wall periods. |
| 2a and 2b · Can one observer time both legs? | [Four complete request and reply runs](ROUND.md) | Even a common unknown detection delay cannot reconcile the two channels at the proposed locations and clock scale. |

## Where the numbers come from

Use the unchanged [Relay law](../law.py) and the [earlier bearing
measurements](../exchange/DEPTH.md). Each origin uses its own
reference interval $\pi/(6\ln3)$ per active write. The [archived
communications](../belt/MAIL.md) use ordinary signs. The following
new preparations measure thresholds at the same detector by
repeating the whole experiment with a controlled input.

| Plan and active length | Driver | Complete deliveries | Active writes |
|---|---|---:|---:|
| [Wait 5, 6 or 7](PLAN.md) | [First scan](runs.py) | [432](receipts.json) | 2,592 |
| [Short return, 9](DETOUR_PLAN.md) | [Paired scan](detour_runs.py) | [504](detour_receipts.json) | 4,536 |
| [Long return, 10 or 12](FAR_PLAN.md) | [Separated patches](far_runs.py) | [288](far_receipts.json) | 3,168 |

These are **102 settings with 12 bisections each**. They share
preparations and randomness. The laboratory chooses the starting
loads, ballot, opening contrasts and polarity, routing offers,
priority errors, initial phase and final detector uniform. Relay
executes the contacts, field response, hand motion, reads, resets,
settlement and delivery. No sign is substituted. These data describe
a calibrated experiment on a candidate law. They give no frequency
of naturally occurring trajectories on random starts.

Every acquisition checks a second legal service order, verifies
the settled record and compares all 20 receivers. The three archives
hold the delivered data. The receipts bind the plans, law, driver,
kernel, terminal settings and 24,480 receiver seals. The readers use
the shared comparisons and controlled settings. An isolated observer
with a single uncontrolled sign has less information. The cap and
release analyses are retrospective. A separate [planned reply
experiment](ROUND_PLAN.md) adds four settlements, 35 active writes
and 80 seals with ordinary detector draws. Its [driver](round_runs.py)
uses the same pinned Collider kernel.

## Reproduce

From the repository root with the model dependencies installed,
run the [checks](test_travel.py) and the other tests in this folder.

~~~sh
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/watch
python -m model.candidate_laws.unison_relay.watch.release
python -m model.candidate_laws.unison_relay.watch.travel
python -m model.candidate_laws.unison_relay.watch.cap
python -m model.candidate_laws.unison_relay.watch.round_trip
~~~

To regenerate the acquisitions in a disposable checkout, run the
three driver modules in the table and then the reply driver, passing the local
Large Defect Collider repository path as the sole argument to each.
They read the pinned kernel from its Git history and replace the
local archives. The [Lean phase identities](Rate.lean),
[segment inequality](ReturnBound.lean), [duration implications](Station.lean)
and [one-clock budget](Round.lean)
can each be checked with Lake from the Lean directory. They verify
specific mathematical steps. Identification of the physical clock,
motion, source and geometry remains open.
