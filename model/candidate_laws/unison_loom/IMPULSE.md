# What can an observer predict before the next record?

**2a · At local version 1 of L2-6093, observer 0 predicts
0.447 on seam 4, with standard error 1.830. At version 2
the opening average is 1.504.** That first prediction
uses only the three contacts and three corner reports in
one home record, with the instrument calibration. This
works throughout the active journal. The loop force
improves the forecast across the four L2 histories.

**2b · A second test predicts 9,996 incoming readings**
before their first appearance at observers 0 and 319.
The same physical clock interpretation for both hands
and gauge readings is possible if each seam starts its
turn at its own appointment. The records still admit
growth, no growth and contraction. Even on the growing
description [two predictions for a free probe](IMPULSE_RADAR.md)
have opposite signs.

[Experiment and follow-ups](IMPULSE_PLAN.md) ·
[Timing argument](IMPULSE_CLOCK.md) · [Gravity comparison](IMPULSE_RADAR.md)
· [Checks](test_impulse.py) · [Lean implications](Impulse.lean)

## 1 · Preparation and receipts

Keep the [Loom law](law.py), all eight fully settled
histories and the same active deliveries to 0 and 79
or 319. The [manifest](manifest.json) has SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The [reader](cutoff_paths.py) checks the two receipts
and [rebuilds the active commitments](journal_range.py).
Use previous-version ancestry, counting a duplicated
measurement once. No time assigned to final delivery.
All tests here are retrospective. The same histories
have served in earlier comparisons.

A version identifies when information becomes available.
The [hand calibration](MODULAR_CLOCK.md) supplies a
different quantity, phase per active write on a given
five-level reference. Equating the duration of one
comoving period to one is a convention. No seconds or
independent optical scale follow from these forecasts.

## 2a · Predicting my own three contacts

[Reader](impulse_home.py) · [All measurements summarized by home and panel](impulse_home.json)

Give the observer the address and detector calibration.
Read its own commitment bytes only. Transfer codes use
appointment order while meters use face order. Match
both by seam before applying the oriented
[electric balance](BALANCE.md). The tests compare these
bytes with both ends' common readings. There are no
unseen link matrices in this forecast.

Let x and P be the estimate of the three electric means
and its error covariance before seeing the opening.
Begin at zero. Use the measured opening average o, the
lower home's signed gains J, the three measured corner
values \(z=(2\Im A-3\Im D)/5\) and closing c.
Write K for the three local rows and columns of the
signed loop matrix, including the degree weights and 1/3.
One update is

1. Combine x with o using \(W=P(P+3I)^{-1}\).
   Replace x by \(x+W(o-x)\) and P by \((I-W)P\).
2. Add \(J-Kz\) to x and \((39/25)KK^T\) to P.
3. Combine with c by the same rule as in step 1.
   Issue x for the next opening with error covariance
   \(S=P+3I\). Score it when the next local write arrives.

Condition on contrasts and transfers. Under the
[specified meters](law.py), opening averages, closing
errors and loop noises are independent. The trigger
and settling decision do not use these errors. Each z
error has variance 39/25. Thus x minus the target mean
is a linear combination of past centred noises.
The new opening discrepancy is independent of earlier
such discrepancies. In fact the covariance between the
updated estimate error and the current discrepancy is
\(3W-(I-W)P=0\). Induct using independence of fresh
errors and joint Gaussianity. This is an error statement
over the instrument draws. It requires no prior over
the unknown noiseless means. The [mode identity](Impulse.lean)
and an independent test with every noise coordinate
check this calculation.

Each number below is a root mean squared error in the
meter's units. The final column is the upper tail of the
sum of squared whitened errors under the reference model.
The copy uses the last closing. The other control removes
the loop term and its propagated noise.

| Homes across four histories | Openings | Forecast | Copy | Omit loop | Upper tail |
| --- | ---: | ---: | ---: | ---: | ---: |
| L1, 0 and 79 | 324 | 1.935 | 2.627 | 2.038 | 0.298 |
| L2, 0 | 1,074 | 1.891 | 2.443 | 2.041 | 0.522 |
| L2, 319 | 1,074 | 1.920 | 2.493 | 2.323 | 0.240 |
| L2, 46 additional homes | 49,404 | 1.891 | 2.446 | 2.141 | 0.395 |
| L2, all 48 | 51,552 | 1.891 | 2.447 | 2.143 | 0.363 |

The additional homes are an exploratory check. Scan the
remaining addresses in order, skipping any that share
a corner with either receiver or a prior selection.
This makes their detector errors disjoint conditional
on the same transfers. Each home uses just its own
records. These are 48 local series on four settlements.

**A discrepancy in the transfer strength.** Keep K fixed.
The change m in the forecast between source coefficients
zero and one depends on transfers alone. With y the next
opening and \(x_0\) the zero-source forecast, sum
\(m^TS^{-1}(y-x_0)\) and divide by \(I=\sum m^TS^{-1}m\).
The standard error is \(1/\sqrt I\) by the same
whitening. Individual 95% intervals follow.

| L2 homes | Transfers | Estimate | Interval |
| --- | ---: | ---: | --- |
| 0 | 46 | 0.404 | −0.262 to 1.069 |
| 319 | 44 | 0.677 | 0.265 to 1.089 |
| Both | 90 | 0.601 | 0.251 to 0.952 |
| Additional 46 | 1,664 | 0.993 | 0.928 to 1.058 |
| All 48 | 1,754 | 0.980 | 0.916 to 1.044 |

The two receivers together fall 2.23 standard errors
below unit response. Keep that result. The wider check
was motivated by it and does not repeat the discrepancy.
Observer 0 alone cannot exclude zero transfer response
with this test. The local forecast tests one component
of the dynamics. These data alone cannot establish a
quantum continuum or a particle species.

## 2b · What will arrive in my next journal?

[Forecast by version](impulse_inbox.py) · [Individual histories and errors](impulse_inbox.json)

On L2-6093 observer 0 at version 23 has enough information
to predict 0.265 on seam 15, origin write 3. This is a
remote measurement. Its first copy arrives at version 24
and reads −0.851. The last closing there was 1.806.
The target is the receiver's next information. A remote
measurement may have happened many origin writes earlier.

For receiver h, let d be its [first header count](INSIDE_OUT.md)
to the nearer of a seam's two holders. Its transaction
at write n enters at \(n+d\). Both ends supply the same
contrast and signed transfer. Use the first version
containing all address headers as the earliest issue time.
Take origin labels 2 through 60 or the active end and
require the target to arrive while the receiver is active.

* The first link prediction needs the first contrast,
  ready at \(1+d\). A loop calculation needs all
  incident links. Its sufficient version is their maximum.
* For the next electric and link predictions take the
  maximum of the old seam version, its two loop versions
  and \(n+d\) for the current transfer. This follows by
  induction from the [update](ACTION.md). No electric or
  loop outcome enters this calculation.
* Issue a prediction only if the required inputs are
  all available strictly before the first target copy.
  Recompute the reference each time with future tuples
  removed, supplying zeros outside the required inputs.
  All selected predictions agree with a separate complete
  replay. Changing inaccessible inputs can change other
  readings and leaves these predictions unchanged.

| Receiver | First copies | Forecast error | Copy error | Upper tail |
| --- | ---: | ---: | ---: | ---: |
| 0 | 2,874 | 1.738 | 2.442 | 0.389 |
| 319 | 7,122 | 1.733 | 2.449 | 0.470 |

The errors here are also root mean squares. The predicted
standard deviation is \(\sqrt3\). The receivers have no
common targets. Two of the eight individual upper tails
are small, 0.0151 for 0 on L2-9093 and 0.0322 for 319 on
L2-8093. Neither meets 0.05/8. Under the same incoming
test the [common opening with delayed gains](IMPULSE_CLOCK.md)
loses by at least 4.91 standard deviations of the
difference statistic on each of the eight panels.

This sufficient input rule yields **zero** next loop
displays and **zero** next openings on the receiver's
own three contacts. The first test above needs fewer
inputs for the local forecast and has larger errors.
These are separate comparisons on overlapping journals.
The second test uses the supplied gauge calibration and
is sensitive to contrast precision.

## Replay the forecasts

From the repository root with the model dependencies
installed, run

```sh
python -B -m model.candidate_laws.unison_loom.impulse_view loom-impulse.html
```

Open the file offline. Select a history, receiver and
reading. Reveal the recorded outcome after inspecting
the prediction. The [export](impulse_view.py) regenerates
the masked forecasts. To reproduce the evidence run the
modules `impulse_home`, `impulse_inbox`, `impulse_order`,
`impulse_phase`, `impulse_replay`, `impulse_events` and
`impulse_radar` under the same package and run
[the tests](test_impulse.py).
