# Can the sender compare the same two events?

**Yes, through changes in its own electric readings.** On 502 returns
in the [Spindle experiment with weaker reads](README.md) the sender has
a second measurement between preparation and return. The two instruments
distinguish an interval counted by local writes from one counted by
crossings. Both instruments use the supplied cadence of the experiment.
A calibration to proper time remains open. The final law has not been
found.

[Reader](station.py) · [First measurements](station.json)
· [Repeat](repeat_station.json) · [Checks](test_station.py)

## 2a · Two readings between the same events

A sharp station marks a start when it reads a charged arrival and resets
its hand. It marks the next charged read before looking at either sign.
Keep an interval if the incoming hand follows the earlier charged unit
back to the station with the same route checks as in the
[return comparison](DESIGN.md). The station can record the readings
locally and check the route after delivery. Receivers 0 and 319
verify the complete active copies.

In the first sample, 12 of 263 returns have an intervening charged
read at the sender. Three of 256 do in the repeat. Process each
settlement in order of ending label, breaking ties by sender address.
Drop a further one in each sample to keep any two stations from
counting the same edge reading twice.

The station reads three contacts. On each, starting with the closing
at the preparation label, subtract the closing from the next mean
opening. Sum separately on the three contacts through the opening at
the return label. Keep the three sums \(Y_i\) even if some intermediate
writes were quiet. The travelling hand uses the opening **difference**.
The station uses the **mean** and the preceding closing. Neither
measurement needs a clock shared with another home.

## 1 · What fixes the calibration?

The [Spindle service](../law.py) uses the [Loom openings and closings](../../unison_loom/law.py).
A closing and the next opening measure the same electric component.
Their difference cancels it. The two opening errors have independent
Gaussian laws with variance six each. The mean has variance three
and is independent of the difference. The closing contributes another
independent error of variance three. This gives a centred residual
of variance six per write. Stops and exchange decisions use only
the signs of opening differences and the previous loads. Hand
probabilities use those differences, the links reconstructed from
them and the transactions. Thus selection, path and hand probabilities
are independent of these residuals under the prescribed sampling law.
Checks use the recorded floating values.

For \(n_i\) local writes the three sums have independent variances
\(6n_i\). Also measure the variance on disjoint unused comparisons
in the same prefixes. Divide the mean of \(\|Y_i\|^2/(3n_i)\)
by that estimate. Under a common Gaussian variance per write the
ratio has the F law with three times the number of journeys and
the number of unused comparisons as degrees of freedom. No mean
is fitted. The intervals use pointwise risk 0.001.

| Reading | First sample | Repeat |
|---|---:|---:|
| Returns | 250 | 252 |
| Local writes | 696 | 678 |
| Crossings | 742 | 776 |
| Unused comparisons | 499,512 | 508,206 |
| Variance from unused measurements | 6.019 | 5.970 |
| Relative variance per write | 0.934 | 1.017 |
| Interval | 0.792–1.114 | 0.863–1.213 |
| Log advantage over one variance per trip | 22.56 | 27.59 |
| Log advantage over variance per crossing | 26.97 | 23.16 |
| Hand log advantage over turning per crossing | 8.33 | 9.91 |

The alternative variance laws allow a free common scale. For a proposed
relative variance \(v_i\), divide the vector of all \(3N\) sums by its
length. Integration of the Gaussian radial coordinate gives log density,
up to terms common to all candidates,

\[
 -\tfrac32\sum_i\log v_i
 -\tfrac{3N}{2}\log\left(\sum_i\frac{\|Y_i\|^2}{v_i}\right).
\]

Compare \(v_i=n_i\) to \(v_i=1\) and to the crossing count.
The hand scores use exactly the same event pairs. The two angle
projections in the records use only the shorter, always moving
subset and still allow widely separated branches. This is a
retrospective comparison on the two recorded samples. The two
scores are reported separately.

## 2b · What remains tied?

A detector with fixed noise per sample, regardless of the duration
of that sample, explains these results directly. A calibrated diffusion
with variance proportional to elapsed duration could also explain
them if durations agree with the reading. The observations cannot
select that second interpretation. A change that varies the interval
independently of the number of meter calls would distinguish them.
No physical velocity, common scale factor or particle mass follows.

Run on the two [replay directories](README.md#reproduce).

~~~sh
p=model.candidate_laws.unison_spindle.return_clock
python -B -m "$p.station" temp/first
python -B -m "$p.station" temp/repeat
~~~
