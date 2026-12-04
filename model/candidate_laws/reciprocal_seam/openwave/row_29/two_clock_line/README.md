# Track the same field line to a different observer

**A localized launch predicts a line at a separate, undriven receiver.**
Read every kick and the receiver finds phase cosine \(2/3\), matching
the source-near reader. On a fresh copy of the same field experiment,
retain only every other kick and the receiver finds \(-1/9\). The field
law and the source are unchanged. The difference is in which interval
the observer actually records. This gives a controlled false positive
for a frequency shift before any proper clock or sky angle is claimed.

## The readings and the held comparison

We use the current radius-7,904 Level 202 electric release, with manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The rank-49 apparatus opens the same three enrolled faces as the
[earlier two-seam receiver](../layer2_receiver/README.md). This time, we
drive only the first outer face and leave the remote rim unbooked. The
same stock retraces its path and parks before free evolution. Returning
the stock does not return the field to the parked reference. The free
flux operator is unchanged.

The two instruments read oriented flux increments at separate private
rims, 1557806148→1557806151 near the launch and 1557806169→1557806171 at
the opposite end. Each read keeps the actual before and after values of
one free kick and compares its local no-booking arm. No near and far
measurements are pooled to recover the line. In the even-kick control the
receiver does not measure the intervening kick increments.

| Registered receiver arm | Held projected readings | Phase cosine per retained interval |
| --- | ---: | ---: |
| All kicks, same localized source | 16 of 16 | \(2/3\) |
| Even kicks only, same localized source | 6 of 6 | \(-1/9\) |
| Central-only source control | 16 of 16 vanish | No selected line |

In the last arm the raw remote field is nonzero, so disappearing from
the chosen spectral channel does not mean no signal reached the detector.
[Fixed design](DESIGN.md) · [Raw and projected readings](line-transfer.json)

## The finite implication

For the three signed face incidences the field recurrence has three
values of the temporal translation operator \(S\), the sum of advance
and regression by one kick. They are \(a=4/3\) and \(a\pm\sqrt2/9\).
The target mode is odd on the two ends. Its field transfer is visible
even to a single private seam at each end if that observer compares a
five-sample window. Apply the polynomial \((S-a)^2-2/81\) to that
window to kill the two other lines, then divide by its value at \(a\).
This filter uses the authenticated face incidences, not a fit to a
remote spectrum. The first seven near readings give three projected
values \(-7/9,8/27,95/81\), which fix the recurrence and the held
opposite-sign trace. The independent even-kick receiver uses the
three squared-and-shifted roots of \(S_2=S^2-2\) and forecasts the same
projected line without filling any absent raw samples.

If consecutive samples satisfy \(y_{n-1}+y_{n+1}=2c y_n\), spacing
the reads two kicks apart gives \(y_{n-2}+y_{n+2}=2(2c^2-1)y_n\).
The [finite Lean proof](SkipLine.lean) checks the step and the exact
\(-1/9\) marker. The old [phase theorem](../layer2_receiver/PhaseLine.lean)
then states the missing physical input. Match the same **unwrapped**
phase advance on independently calibrated clocks, and the physical
frequency ratio is the inverse ratio of the elapsed durations. No
numeric conversion to seconds is needed for that ratio.

These are cosine markers. They do not recover a signed or unwrapped
phase on their own. The five-sample projection can amplify an absolute
error on each parked-subtracted contrast by up to **449** for one-kick
sampling or **26.60** for two-kick sampling. The reported exact rational
test does not qualify a noisy physical detector.

## Why this matters to the OpenWave rows

The test improves the instrument for **OW-27 and OW-29**. We know the
selected line reaches an undriven site and we have a usable control that
changes the inferred cadence marker without changing the field. We have
not supplied a common proper clock, a null transfer law, a second
transverse mode, or an independently calibrated limiting speed. The
Rank 49 release does not contain matched terminal hands for its birth
and work receiver. [Clock audit](../../row_27/FIELD_CLOCK_ENDPOINTS.md)

For **OW-28 and the Layer 2 survey**, the next small comparison is not
more field steps at the same cadence. It is an independent source and
receiver interval on this same tagged line, with a stationary and a
deliberately shifted clock control. For a sky prediction, use two
independently calibrated directional baselines on the same received
signal. The causal order alone does not identify these inputs. A
fixed-capacity horizon theorem may instead establish the vacuum term
without detecting a tiny late drift, but attaching the recoverable code
or area to the physical horizon is separate.
[Cosmological observer check](../../row_28/BAO_OBSERVER_CHECK.md)

No row grade changed, no final submission was prepared, and no large
simulation or cloud instance was used.

## Reproduce

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.two_clock_line.receive_line "$archive" --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_29/two_clock_line/SkipLine.lean)
~~~
