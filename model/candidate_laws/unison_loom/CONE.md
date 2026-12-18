# Can loop reports rule out a slow light cone?

**2a · Measurements.** Yes, conditional on the support, clock and
propagation assumptions below. On the four 320-home settlements,
restrict the decoder to reports outside a cone moving at **half**
the speed predicted from the two large angular bands. It recovers
all four hidden words. At the predicted speed the same procedure
recovers one. Its sensitivity is poor there.

[Timing plan](CONE_PLAN.md) · [Geometry](RELATIVITY.md)
· [Selection and scoring](cone.py) · [Results](cone.json)
· [Checks](test_field_time.py) · [Clock](STEP.md)

## What question can these records answer?

**1 · Preparation and 2b · Agreement.** Use the [opening tag](FIELD_TAG.md)
on the existing settlements. Receivers 0 and 79 or 319 can make
the same retrospective comparison. The three hidden bits are
magnitudes from home 0's initial comparison differences. Load
allocation depends on their signs, which remain visible. Conditional
on those signs, folded remainders, other initial contrasts and
load transactions, all eight words have equal probability under
the specified independent Gaussian draws. No new signal was sent.
The test does not use tags in the journal hashes or hand outcomes.

The hypothesis adds a **local** interpretation to the global
harmonics. Suppose the tag is first available in home 0's triangle
at the initial opening. Treat each recorded loop as a point
measurement at its corner and its active origin lag as elapsed
steps. Assume that, with the stated conditioning, there is no
other path or prior correlation carrying tag information to
those measurements. A relativistic account of *all* these channels
would need its local sources, clocks and detectors to meet such
conditions. A local commutator for a scalar with a prescribed
external drive cannot prove them.

Let d count edges from the closest source vertex in the corner
mesh with small edge length Δ. Extend d affinely over each
triangle. Its vertex values are equal or differ by one. Its
gradient has magnitude at most the inverse altitude, and the
function vanishes on the source triangle. Every path to the
corner therefore has length at least \(\sqrt3\,d\Delta/2\).
For a proposed speed v include a report only if
\[
 \sqrt3\,d\Delta/2 > v h(t+\epsilon)+a\Delta .
\]
Here t counts active writes since the opening, using the
hypothesized common calibration h. The primary comparison sets
\(a=\epsilon=0\). The wider support allows one small edge in
total and one additional write. A lower distance bound can
omit eligible reports. It cannot admit a late one under the
assumed placement.

## What the receivers found

Use all four quadratures once per selected corner and write.
The nominal speed is fixed by the first two bands of the
subdivision-5 [polyhedral calculation](facets.json).
On L2 it corresponds to 0.4005 small edges per write. For each
candidate word, evaluate the likelihood of **only** the selected
reports under the calibrated Loom reader. Use the same score
even when testing other cones. Under the absence of tag
information, the true words are exchangeable conditional on
these observations. Count ties in the upper tail over all
\(8^4\) assignments.

| L2 cone | Corner reports | Words recovered | Assignment tail | Spread, nats |
|---|---:|---:|---:|---:|
| Half speed, point | 12,412 | 4/4 | 1/4,096 | 37.970 |
| Predicted speed, point | 7,776 | 1/4 | 0.1243 | 0.218 |
| Predicted speed, wider support | 5,544 | 0/4 | 0.5090 | 0.000023 |
| Double speed, point | 4,092 | 1/4 | 0.2246 | 0.0155 |

The slower control survives a four-way Bonferroni correction.
Without L2-6093 the half-speed tail is 1/512, and the predicted-speed
tail is 0.137. On L1 those values are 0.0022 and 0.184.
The subset checks overlap. These are archive follow-ups.

The last column sums \(s\,E_b\|\mu_b-\bar\mu\|^2/2\) across
settlements. It is the average divergence of the eight binned
forecast Gaussians from one common Gaussian with their mean
and the same noise. It bounds mutual information from above
in that forecast model. A tiny spread indicates little expected
power. **Failure to reject the predicted speed does not measure
a front there.** Under the point convention at the nominal
speed, even the model predicts small nonzero differences outside
the cone. The exact finite locality statement uses the hop
bound in [the tag calculation](FIELD_TAG.md).

This timing comparison does not measure a freely chosen signal,
a return trip, relative motion or time dilation. It gives no
upper bound on a universal speed. The [commitment returns](JOURNAL_RANGE.md)
answer a separate question about which versions contain other
versions in their ancestry.
