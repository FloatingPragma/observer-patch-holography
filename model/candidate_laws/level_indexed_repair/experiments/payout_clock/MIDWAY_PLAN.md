# Can a third signal measure part of a trip without changing it?

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
Start three payments at one receiver. Compare the third with
the second at 4448, and the first with the second at 4468 on
the same copy. Check whether the shorter comparison predicts
when the instrument changes the longer one. The final law is open.

## Ordinary openings

Start from seed 1477, placement 7110. Label five is at 4458.
Give each worker one unit except 4468. It gets three for the
control, four for the probe. Repeat the probe muting label five.
No external intervention follows. Use both receipt priorities
and both traversals through settlement. Retain every failure.

Use all $i,j,t$ in $-1,0,1$ and k from $-2$ through 2.
In increasing menu order supply these initial doors.

| Control | Registers | Doors |
|---|---|---|
| i | 4378 | 2, 1, 0 |
| j | 4450 | 1, 0, 2 |
| k | 4435, 4524, 4425 | 011, 010, 012, 202, 220 |
| t | 4403, 4401 | 12, 22, 21 |

In every case set 4478, 4475, 4458, 4460, 4395, 4410, 4415,
4412, 4406, 1356, 1359, 1352, 4361, 1303, 1300 to
1, 2, 1, 0, 0, 1, 1, 2, 2, 1, 2, 2, 2, 1, 2 respectively.
The changed return route frees the third door. All Y options
now reach 4448. The $j=-1$ trip differs from the earlier
[nested comparison](NESTED.md) even though its score agrees.

## Forecast from the separate paths

The opening recurrence gives reference and unprobed return
counts $26+2k$ and $26+2(i+j)$. The second trip reaches 4448
after $14+2i$ payments. The third reaches it after $14+2t$.
These are design calculations. The following comparisons test
their interaction in the native repair.

* Read 4448's first two postings. Predict that 4455 arrives
  first for $i<t$, both arrive before reissue for $i=t$ and
  4401 arrives first for $i>t$.
* For $i=t+1$ predict one intake from 4448 and 4452 at 4455.
  At $i=t+2$ predict a payment back to 4448 before the one
  from 4452 arrives. Thus the probe can advance the onward
  payment by at most one round trip over that contact.
* At 4468 compare the return from 4427 with that from 4471
  by the first two postings after the initial issues. Predict
  the sign of $k-i-j$ in the control. With the probe predict
  the sign of $k-i-j+1$ if 4401 arrived strictly first at 4448
  and the unchanged sign otherwise. Test against always keeping
  the control result and always using $k-\min(i,t)-j$.
* At 4452 predict label five on its third receipt exactly
  when $i\ge t$ on the unmuted probe. Require the bit on
  the return from 4471 to agree when available in the first
  intake. Muting must leave every contact unchanged.

A balance here means two receipts before another issue. Check
the signed paths and the window boundaries. A contact count
does not assign a physical duration to a flight or a relay.
