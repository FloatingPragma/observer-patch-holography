# Can a receiver tell time from a gauge interaction?

**Every one of the 320 homes on each of four settled
spheres can forecast a set of electric readings before
their first copies arrive.** Together 180 receivers
suffice to cover every seam. On 83,520 distinct readings
the root mean square error is 1.732, against 2.447
for copying the last closing. The expected detector
noise is \(\sqrt3\).

A second question asks whether a change in a local
period can hide in a change of gauge strength.
[The inverse calculation](LOCAL_RATE_INVERSE.md)
separates them at the level of measurement
probabilities. [The source test](LOCAL_RATE_SOURCE.md)
uses those same instruments on a measured kinetic
difference. A small fitted delay fails to predict the
next sphere consistently. Physical gravity remains open.

[Plan and follow-ups](LOCAL_RATE_PLAN.md) · [Receiver calculation](local_rate_inbox.py)
· [Scores and receiver assignments](local_rate_inbox.json)
· [Tests](test_local_rate.py) · [Local implications](LocalRate.lean)

## Replay the next receipt

From the repository root run
~~~
python -B -m model.candidate_laws.unison_loom.local_rate_view loom-local-rate.html
~~~
Open the file offline. Choose a sphere, a home, a seam and
an alternative. Reveal the next receipt. Each orange point
is a recorded opening. The solid green curve predicts
the opening from the first contrasts and earlier transfers.
The file holds rounded values for display. The
[calculation](local_rate_inbox.py) checks the available
prefix before comparing the outcomes.

For example, on L2-6093 at local version 40, observer 0
predicts −0.753 on seam 18. Homes 208 and 224 record the
opening at their write 19. The shorter import path takes
22 versions, so the first copy arrives at version 41.
The measured reading is −1.496. The previous closing
was −0.730. This one reading gives very little separation.

## 1 · What was actually delivered?

Reuse the [eight complete Loom settlements](manifest.json),
manifest SHA-256
~~~
e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902
~~~
The [archive check](cutoff_paths.py) verifies matching
active records at 0 and 79 on L1, 0 and 319 on L2.
It rebuilds the local commitment bytes and parent links.
The 320 local histories on each L2 sphere are recovered
from those matching deliveries. No replica or altered
sphere supplies a measurement.

Count active commitments at each origin starting at 1.
The first header propagation follows the previous-version
parents. The [ancestry calculation](inside_out.py)
recovers the delay to each origin at each receiver and
checks it against graph distance. No proper duration is
attached to an import. The [hand phase](MODULAR_CLOCK.md)
and the [gauge period](LOCAL_RATE_INVERSE.md) are
distinct calibrations.

## 2a · What can one home know in advance?

Fix a listener. Let \(d_e\) be the smaller delay to the
two endpoints of seam e, and \(D=\max_e d_e\). Both
endpoints keep the same two opening values and compatible
load tuples. For each origin label t, by receiver version
\(t-1+D\) it can reconstruct one copy of every seam
comparison through label \(t-1\). For any seam with
\(d_e=D\) the first opening copy at t arrives at the
very next receiver version. This is a statement about
the [order of access](LocalRate.lean). The remote
measurement can have been made earlier.

The first comparison on each seam supplies its calibrated
pulse. The load tuples supply the lower endpoint gain on
each visit, with the slot order checked against its side.
The [action](ACTION.md) then predicts the previous closing
mean, hence the next opening mean. Only weights of the
tested action, the public addressing and those earlier
records enter. Keep the lowest address on ties when
assigning a unique listener. Each home can also use its
own eligible seams irrespective of that assignment.

The maximum delay D is 20, 21 or 22. Every seam occurs
among the most delayed for a listener with D equal to 20.
For the pooled comparison assign the smallest such listener
to each seam. This gives 180 addresses. The choice uses
only parent links. All local scores use overlapping panels.
No corner satisfies the same sufficient delay condition
for its loop report, which has more holders.

The first label tested is 5. For the source alternatives
this ensures access to all homes' first three writes at
issue, including the initial stocks of write 3. Stop at
60 or the last receipt during active repair, whichever
comes first. The range is descriptive. An incoming
prediction can be made without knowing when the sphere
will settle. The final comparison omits receipts that
never arrive during active repair.

| Sphere | Opening labels | Receiver versions at issue | Distinct forecasts | Root mean square error |
| --- | --- | --- | ---: | ---: |
| L2-6093 | 5–60 | 24–79 | 26,880 | 1.734 |
| L2-7093 | 5–60 | 24–79 | 26,880 | 1.725 |
| L2-8093 | 5–46 | 24–65 | 20,160 | 1.734 |
| L2-9093 | 5–24 | 24–43 | 9,600 | 1.739 |

Decode the earlier of the two copies directly from
the commitment bytes. Verify, at every home, that this
method recovers precisely the input prefix used in
the calculation. Earlier issues use shorter prefixes
of the same arrays. Processing in one batch is valid
because the recurrence never refers to a later gain.
At a separate cut on each sphere replace every unavailable
payload byte with 255 and repeat the predictions.
They agree exactly. A [random byte check](test_local_rate.py)
on L2-9093 also compares the predicted means with a
different solver. Both endpoint copies of each outcome
agree. Score each once.

## 2b · Which interpretation survives comparison?

In their separate panels all 320 homes on all four
histories beat copying the previous closing. Removing
the transfer contribution gives pooled error 1.896.
The ordinary standardized sum of squared errors has
upper tail 0.510. These are retrospective comparisons
of actual first receipts. The trials were chosen
after other tests of these same histories.

For the [source trial](LOCAL_RATE_SOURCE.md) with
period coefficients +0.001 and −0.001 the ordinary
forecasts gain respectively 16.00 and 11.61 nats on
this panel. Rounding the first pulses to 16 fractional
bits costs 156.34 nats even without a period change.
At 24 bits the cost falls to 0.38 nat. The later
measurements are sensitive to the details of the
preparation. The larger group has much more power
than a typical home. At home 0 on L2-9093, the
unit-coefficient trial beats the ordinary forecast by
0.01 nat on its own panel of 54.

The experiment establishes predictive use of earlier
measurements. It gives neither a propagation time
for a light signal nor a location in three dimensions.
The gauge reading can be compared with a proposed
optical interval once their correspondence is specified.
