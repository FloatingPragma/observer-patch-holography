# Can two stations compare their clocks as their views grow?

**Two homes exchange the same sign of charge twice. Between
the events, each home's record comes to depend on at least
twice as many origins. Both hands and electric meters reject
one proposed clock conversion, a rate that grows as the cube
root of that count.** The observations allow equal rates at
the two ends. There is no measured light travel time here.

This comparison uses Unison Spindle and the matching Loom
control on the [48 settled L2 pairs](BLIND.md#reproduce).
The final law has not been found.

[Selection](station.py) · [Calculations](intervals.py) ·
[Measurements](intervals.json) · [Checks](test_intervals.py)

## 2a · What the receivers compare

On L2-428093, home 33 sends a double to home 18 at local
reports 1 and 47. At the first event each home has only its
own first measurement in its active ancestry. At the second
event each has all 320. Homes 0 and 319 can check the two
events in their delivered copies. They can reconstruct which
measurements entered each history after settlement. An active
commitment to a record does not establish access to its full
contents during repair.

For each home count the origins \(N\) of first measurements
in its ancestry at its own report \(t\). This counts the homes
at fewer than \(t\) imports, since each import reads a previous
version. Check those counts by walking the journal dependencies.
A count can increase with every distance fixed.

Match the [two transfers](DESIGN.md#can-both-ends-time-two-transfers-as-their-views-grow)
through local report 48 or settlement. Use reciprocal exchanges
where each hand crosses once. One home sends a vacancy or
double, the other sends a unit load. Use the same ordered pair
of homes and the same sign of retained charge on both sends.
This identifies repeated events. The load may come from
different preparations.

Of 2,817 repeated choices, 1,258 remain after the growth
condition and keeping stations disjoint within each settlement.
Each selection uses only opening differences, appointments
and transaction words. A check using the partners in local
appointment order counts the exchanges independently. The
example above has the longest interval. Counts pooled across
spheres test a common calibration. Each pair compares its own
events. No shared origin of physical time enters.

### Both ends can recover a sequence of readings

After the first exchange each station prepares a hand at
reset. Its free turns occur at that station. A transfer
triggers a read at the end of the report. If the hand moves
several times during that report, follow it to the last
analyser. Assign its sign to the station that supplied the
free turns. Repeat through the second exchange. The recorded
reset intervals must meet exactly, with no gaps or duplicate
signs. This check covers 23,638 local reports at each end.
Equal numbers of labels follow from the contact protocol.

Use the [frozen forecast](BLIND.md#forecasts-recorded-before-the-fresh-run)
for the numerator. In the denominator vary both rates freely,
taking a separate constant pair for each role. For the
[quadratic likelihood bound](BLIND.md#why-the-outer-intervals-cover-the-three-angles)
set the extra crossing angle to zero. Evaluate the polynomial
and its two derivatives by Fourier sums at the centres of
\(2048^2\) squares. Use the same curvature allowance, cutoff
and padding. The table gives outer bounds in radians per
local report, in a chart about the signed learned angles
nearest zero. Each row has risk at most 0.001 under the
independent sign calibration. The port pulses and transport
use the same calibration as the
[sign forecast](BLIND.md).

| Role | Signs | Low turn | High turn | Log score against growth |
|---|---:|---:|---:|---:|
| Spindle source | 6,409 | 0.3320–0.6082 | 1.2508–1.4533 | 337.82 |
| Spindle target | 6,516 | 0.4486–0.8936 | 1.2998–1.6159 | 357.27 |
| Loom source | 6,409 | −0.2706–0.0885 | 0.3333–0.5911 | 159.41 |
| Loom target | 6,516 | −0.1939–0.1897 | 0.3824–0.6617 | 123.43 |

On this branch the Spindle target divided by source turn
lies in 0.7376–2.6908 on the low channel and 0.8944–1.2919
on the high channel. These bounds use both role sets, with
combined risk at most 0.002. They do not constrain extra
whole turns. The likelihood ratio to the frozen forecast
always retains that forecast.

The final column tests a specified change in the readings.
At each home multiply each learned turn by \((N/320)^{1/3}\)
at that local report. Replay all five components, including
the order of the port pulses. Compare the joint probability
of the observed signs at constant rates to the probability
with this change. Every score in favour of constant rates
exceeds \(\log 1000\). The choice of signed representatives
matters for fractional scaling. The result tests this
calibration only.

### An independent check from the other contacts

Use each station's two other electric contacts. Omit a
contact if the other home is also a selected station.
Within each interval take equal halves of consecutive
reports, dropping a middle report when necessary. At each
report subtract the preceding closing from the mean opening.
The meter reads the same electric component twice. Under
the [meter calibration](../return_clock/STATION.md) the errors
are independent centred Gaussians of variance six for the
difference. Only the opening contrast enters the transfer
and sign forecasts. The other contact readings are identical
on matched Loom and Spindle. Count them once.

The 76,850 residuals have mean square 6.0123. Under a common
variance per group, the ratio of two mean squares divided by
the true variance ratio has the F law with the two counts as
degrees of freedom. With risk 0.001 per comparison the target
to source variance ratio lies in 0.9678–1.0351. The second
half to first half ratio lies in 0.9539–1.0202.

For a separate comparison, give the residuals \(r_i\) variances
proportional to \(g_i=(N_i/320)^{1/3}\). Discard their common
scale by retaining only the direction of the vector. Integrating
the Gaussian density over radius gives the log likelihood
advantage for constant variance

\[
 \frac12\sum_i\log g_i+
 \frac n2\log\frac{\sum_i r_i^2/g_i}{\sum_i r_i^2}
 =2245.34
\]

to two decimal places. This test assumes one free scale for
the whole comparison. Its result overlaps the following test.

### A different calibration for every pair

Match the first reading of the earlier half with the first
of the later half on the same meter, then the second with
the second, and so on. Allow a new positive variance scale
for **each pair**. For 36,764 pairs the count changes.
Test a variance ratio \((N_2/N_1)^b\) within each pair.

Let \(s=b\log(N_2/N_1)\). For two independent centred Gaussian
residuals \(u,v\) in order, the ratio \(v/u\) has a Cauchy
density of scale \(\exp(s/2)\). The log advantage for equal
variances from that pair is

\[
 \log\frac{u^2 e^{s/2}+v^2 e^{-s/2}}{u^2+v^2}.
\]

A common multiplier cancels. Sum over disjoint pairs. The
result is convex in \(b\) and vanishes at zero. Invert it at
\(\log 1000\) by bisection on each side, retaining the outer
endpoints with numerical padding. Under this family the
power lies in **−0.0577 to +0.0305** at risk 0.001. That
allows a variance factor of 0.9608–1.0214 per doubling.
The log score against \(b=1/3\) is 469.57.

## 2b · What would establish a physical change?

Both stations can compare local instruments between the same
two contacts. Relating the meter variance to a duration needs
a calibration of the noise per unit physical time. The hands
need the number of turns and a link between their phase and
that duration. These measurements test two proposed responses
to a growing history. They leave the physical conversion open.

The repeated transactions are common events. They contain
no separate clocked emission and delayed reception of a
freely propagating spectral line. To measure a shift, identify
those two records independently, compare the emitted and
received periods and test another frequency or return range.
A model of the microwave sky would also need a forward
prediction of what reaches a late detector. The present
comparison supplies no cosmic expansion rate.

## Replay

Use the [paired manifests, seeds and digests](BLIND.md#reproduce).
From the repository root run

~~~sh
python -B -m model.candidate_laws.unison_spindle.registration.intervals temp/validation
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration
~~~
