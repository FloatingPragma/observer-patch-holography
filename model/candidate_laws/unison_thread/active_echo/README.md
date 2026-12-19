# A local question, a remote measurement and a timed reply

**On two complete L1 settlements home 0 decodes 93 of 96 remote
measurements.** It uses its own challenge, departures and arrivals.
A control that ignores the remote measurement gives 52 of 96.
Changing the switches to prevent retries gives 384 of 384 on two
other settlements. The two clocks can be compared. Range remains
unidentified.

[First plan](PLAN.md) · [First results](results.json) · [Two-write switches](GUARD_PLAN.md)
· [Results](guard.json) · [Clock bounds](CALIBRATION.md)
· [Source and delay](SOURCE.md) · [Replay](REPLAY.md)

## 1 · What the laboratory controls

Use the [Thread law](../law.py) at every contact. Place a double
or vacancy at 0 and its opposite at 79, otherwise singles. Use
three induced paths between A = 0 and B = 6. These homes share
no corner. While the apparatus runs, it orders the two fresh
offers on boundary links to keep the deviation inside the paths
and the compensating one at 79. Endpoint switches can launch,
hold or receive. Swaps retain each offer sum and absolute difference.
The primary experiment leaves each interior path offer untouched.
All switches are released before final settlement. These are controlled
experiments. The preparation and response protocol are supplied.

On each cycle A measures the sign X of the difference between
two absolute opening contrasts on its links to 16 and 3. It sends
by the selected eight-edge path. B reads the last neighbour as
9 or 20, recovering X. On that same write B measures its own
bit K in the corresponding pair of contrasts. Each endpoint uses
only already committed local records to decide subsequent settings.
The answer takes a separate three-edge path through 7 and 4.
When $K\ne X$ the station waits W extra writes before sending.
The prompt control ignores K. Every retry following a reflection
stays in the original cycle.

## 2a · What A knows before consulting B

The [local reader](read.py) counts D from the first launch to the
first return from 4. A predicts K = X if D is at most the threshold
and K = −X otherwise. Only A's records enter the guess. A separate
reader reconstructs K and the switches at B. Each clock uses
$\pi/(6\log3)$ per active write at its own origin.

| L1 start | Path interior | W used by B | Threshold | K correct | Ignoring X | Observed D | Last active write |
|---|---|---:|---:|---:|---:|---:|---:|
| 1771001 | Ordinary + | 96 | 96 | 46/48 | 22/48 | 9–258 | 4,357 |
| 1771002 | Ordinary − | 96 | 96 | 47/48 | 22/48 | 14–288 | 5,689 |
| 1771003 | Ordinary +, prompt | 0 | 96 | 26/48 | 26/48 | 6–235 | 2,100 |
| 1771004 | Ordinary −, prompt | 0 | 96 | 26/48 | 25/48 | 10–137 | 2,204 |
| 1771005 | Forward + | 10 | 10 | 41/48 | 26/48 | 3–80 | 933 |
| 1771006 | Forward − | 10 | 10 | 43/48 | 25/48 | 5–25 | 732 |
| 1781001 | Forward +, guarded | 10 | 11 | 192/192 | 97/192 | 6–21 | 3,160 |
| 1781002 | Forward −, guarded | 10 | 11 | 192/192 | 95/192 | 5–21 | 3,261 |

All requested cycles completed. B recovered every X. Under the
[plan's null](PLAN.md) K remains a fair unseen bit conditional on
the available prediction and the previous trials. The two ordinary
coded histories separately give log evidence 17.265 and 18.364,
above $\ln 1000$. Both prompt histories give −4.707. Timing includes
the wait and the cost of failed attempts. The controlled double and
vacancy transmit classical information. Quantum coherence of that
message and spontaneous replies remain untested.

### Why the first forward control failed

The first prediction required perfect replies with every interior
offer pointing forward. It failed twelve times. The first interior
contact could occur before the launch. When the endpoint changed
to receive on the next write, it could pick up its own outgoing
deviation. Each such retry contributes two movements and costs two
labels. The corrected time excluding the deliberate hold and two
labels per retry is always 1 through 10. All twelve wrong answers
had no extra hold. This retrospective correction leaves the original
scores unchanged.

The new preparation guards each departure for two writes. The
station waits an extra write before changing to a new launch.
Then the first neighbour can pass the deviation by the second
write even if it missed the first chance. Each later contact
waits at most one more write. The eight outward hops take 0 to 7
labels and the three returning hops 0 to 2. With the two-label
turnaround, D excluding the extra hold lies between 2 and 11.
The two sets of possible D are disjoint. Every guarded trip has
11 measured movements without a retry. This explains the success
using the actual contacts and the declared apparatus.

## 2b · What the clocks agree on

Delivered comparisons at 0, 6 and 79 match at seal on each history.
The [endpoint inequalities](CALIBRATION.md) bound a constant relative
clock rate without taking active labels as simultaneous. Variable
processing times leave zero minimum propagation time possible.
In particular the eight outbound and three return edges are **not**
a reciprocal optical path. The [six-station test](../six_stations/README.md)
needs additional calibration. For returns without switches see
[one home on an ordinary sphere](../unique_return/README.md)
and the [ordinary one-contact response](../return_key/README.md).
