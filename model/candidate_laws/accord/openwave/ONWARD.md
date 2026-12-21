# Can the first probe direction predict a second move?

**Yes, if the receiving home keeps the final detector direction.**
A double or vacancy travels from 4 to 0. On the next question,
0 and 6 record an onward move with probability .167966 or .155478,
depending on how 4 probed its hand. The two signs agree. Exchanging
the target address in a matched preparation leaves the same two
predictions. Averaging over the final probe direction removes the
effect on 0's readiness.

[Calculation](onward.py) · [Receipt](onward.json) · [Archive comparison](TRACKS.md).
This is a conditional prediction using the native instrument on
a possible first sweep. The archive is a separate preparation.
Run `python -m model.candidate_laws.accord.openwave.onward` from the
repository root.

## 1 · A preparation allowed by the registered shuffle

Use the five copies of the opening $j=1$, low-cost label at
0, 1, 4, 6 and 15. Put doubles at 0 and 6, vacancies at 1 and 15,
and opposite loads at 4 and 13. Distribute the remaining seven
doubles and seven vacancies among the 14 remaining homes. Assign
the other 15 memory labels to those homes and 13, which never
participates in the retained questions.
All specified assignments have positive probability.

Match four distinct contacts in one sweep. On 0–1 and 6–15 keep
positive answers at both ends on axis 0. Both contacts make
singles. On 0–4 keep two positive answers and the moving odd
choice. Use axis 0 at 0 and vary 4's axis $u$ over all twelve.
This is tick 1 at 4 and tick 2 at 0. On 0–6, ask both ends along
axis 0. Keep **all** answers and both odd choices. The contacts
can occur first in the indicated order, with the first two
interchangeable. No global sweep duration is assumed.

In a separate preparation interchange the roles of 1 and 6 as
target and first partner. Use initial pairs 0–6 and 1–2 and put
the fifth low-cost label at 2 in place of 15. The first members
of those pairs start double and their partners vacant. The last
question is now 0–1.

## 2a · Which prediction changes?

For each of the two targets, both source signs and twelve initial
axes apply the [two Kraus operators](../memory.py) and carry the
actual conditional memory along the changes of load. The incoming
probe direction is independent of the contact address. At the last
question, positive answers would be tick 3 at 0 and tick 2 at the
target. Each endpoint has its own local question, with conditional
probabilities $p_0,p_h$.

| Axis at 4 relative to the last axis at 0 | $p_0$ | $p_h$ | $p_0p_h/2$ for movement |
| --- | ---: | ---: | ---: |
| Same or opposite | .579597 | .579597 | .167966 |
| Any other port | .536503 | .579597 | .155478 |

All of the preparation selections have positive weight. The fair
odd choice gives the factor one half. A reset to the opening
sector at 0 gives .544239 for either setting. Averaging over the
last axis at 0 gives .543685 for **every** initial axis, including
the opposite. Changes of sign at 4 and 13 preserve the transfer
pattern and hence the instrument inputs on the two paths.

## 2b · What the comparison identifies

The receivers can infer an earlier direction from later conditional
frequencies. These are directions of probe settings. The experiment
does not show a preferred bearing of free motion, a spinor sign,
an electric force or a frequency rigidly tied to mass. To test
a spatial direction, keep the target's prior record and price fixed,
sum over fresh settings and vary its bearing independently of the
probe. Here that last averaging removes the directional contrast.
