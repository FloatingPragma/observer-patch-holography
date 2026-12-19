# Can the first loop response serve as a light arrival?

**2a · What the receivers can learn.** In four settled Unison Loom
histories, observers 0 and 319 can recover six hidden opening bits
from six other loops. By local write 3 all six settings affect every
forecast. Even with the other five bits given, the best predicted
success for any one bit is below **54.5%** then. At write 18
the true six-bit word ranks first in all four histories.

**2b · What the timing implies.** Treating the first changes in
the calibrated means as exact arrival labels fails a directional
light timing test, even with separate clocks at the six receivers.
A quarter of a write of error suffices for a fit. The measurements
cannot resolve those leading changes as arrival times. A physical
clock comparison needs an independent timing signal or a bound on
the detector delay. Loom is a candidate. The final law is open.

[Six settings](front_delay.py) · [Two detector groups](ideal_recognition.py)
· [Checks](test_front_delay.py) · [Error bound](FrontDelay.lean)
· [Travel and response](PROFILES.md)

## 1 · What is changed?

Take the [four level 2 settlements](manifest.json), bookings
6093, 7093, 8093 and 9093. The LF manifest SHA-256 is
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`. The recipients check
the same active records after delivery. Use the first 44 writes
at each origin, the common [detector window](DELAY_PLAN.md).
Each label counts three local appointments. No time is assigned
to delivery. This is a second analysis of known data.

On the received graph take the first corner with six neighbours
where each direction has a corner two steps out reached through
that neighbour alone. Break ties by address. This gives hub 12,
incident seams 60 to 65, and loop receivers 0, 1, 13, 14, 17, 18
in neighbour order. Match each receiver with the seam to its
neighbour. The numbers identify records on the carrier.

Use the [opening contrasts](DELAY_READER.md) on the six seams.
For each one set \(z=(\mathrm{lo}-\mathrm{hi})/\sqrt{12}\),
\(u=2\Phi(|z|)-1\), where \(\Phi\) is the standard normal
distribution function. Keep the sign and the bin of \(u\bmod
1/2\) of width \(2^{-40}\). Withhold all six upper half bits
at once. Give the reader no parities. The other first opening
contrasts, layout, ports, calibration and recorded gains are
available. No seed or hidden links enter. The signs fix the
comparators, so these changes preserve all transfers and the stop.

Under the ideal independent Gaussian openings the six bits remain
independent and fair after this disclosure. Compute all 64 choices
at bin centres using the [calibrated update](READER.md). Bit 0
is the first seam in neighbour order. The true choices are
33, 55, 28 and 36. For these settings a [second calculation](reach.py)
at full precision changes any predicted component by less than
\(3\,10^{-6}\) through 44. This check covers the recorded settings.
The binary accuracies below refer to the specified midpoint
alternatives. A bin average would require integrating the means
over the undisclosed remainders.

## What changes first?

For each bit hold the other five fixed in each of 32 ways.
Initially only the loops at the two ends of the changed seam
contain a changed link. In one update the incident loops can change their links.
Each further update extends the possible response by at most
one graph edge. Hence a corner at distance r from the nearer
end has identical means through label r. This uses unchanged
gains and the local [loop force](ACTION.md).

The comparison checks all \(4\times6\times32\times6=4608\)
first responses. With i the changed bit and j the loop, the
first difference of the four predicted trace components occurs at

\[
 D_{ij}=3-\mathbf 1_{i=j}.
\]

Every earlier difference vanishes. At the stated label the
difference has norm above 0.00021. The independent computation
of each of the 64 forecasts agrees within \(10^{-10}\) through
label 3. Removing the loop force leaves every tested receiver
unchanged across all alternatives. These checks distinguish
a response in a forecast from noise in the actual trace.

## How long does recognition take?

For two alternatives with the five other bits disclosed, stack
all four components of all six loops through t. Their two
conditional mean vectors are \(m_0,m_1\), each with noise
covariance \(3I\) under the [meter calibration](PLAN.md).
Project the reading about their midpoint onto the line joining
them and divide by \(\sqrt3\). The log likelihood ratio has
the sign of this projection. The two standardized reading means
are \(\pm\|m_1-m_0\|/(2\sqrt3)\). Thus the best equal-prior
success probability is \(\Phi(\|m_1-m_0\|/(2\sqrt3))\).
The first prefix reaching 95% ranges from 10 to 28 with median
16 across the 768 binary comparisons. Reuse of the same reports
makes the comparisons dependent.

For the six hidden bits together, score each word by minus the
squared residual divided by six. Use the measured loop reports
once each. Rank the true word, counting all scores within
\(10^{-7}\) of it or higher. For the last column sum scores
across histories and count all assignments that do as well
under the same convention.

| Through label | Highest binary accuracy | Four word ranks | Assignments out of 16,777,216 |
|---:|---:|---|---:|
| 1 | 50% | 64, 64, 64, 64 | 16,777,216 |
| 2 | 51.33% | 37, 3, 44, 37 | 5,681,937 |
| 3 | 54.43% | 7, 15, 1, 12 | 321,661 |
| 6 | 77.53% | 11, 6, 4, 29 | 363,162 |
| 12 | 98.80% | 20, 1, 1, 5 | 1,180 |
| 18 | 99.98% | 1, 1, 1, 1 | 1 |
| 24, 32, 44 each | above 99.99% | 1, 1, 1, 1 | 1 |

Under conditional independence of all scored readings from
the hidden bits, each of the \(64^4\) assignments has equal
probability. The chance of a unique top match at any of the
nine listed prefixes is bounded by \(9/64^4\) for this fixed
menu. This calculation covers neither selection among other
experiments on the archive nor variation over fresh preparations.
Recovering the word gives no direct observation of the earliest
nonzero change.

## Can any six clock calibrations give point delays?

Fix a common background word and compare its six single bit
flips. For receiver j let the readings corresponding to labels
2 and 3 be \(a_j,b_j\), with \(a_j\ne b_j\). Allow any such
calibration held fixed over the six questions. Test the
[directional formula](DELAYS.md) \(P_{ij}=T_i-n_j\cdot X_i\)
with three coordinates of \(X_i\), any emission times and any
fixed bearings. Normalize each column as
\((b_j-P_{ij})/(b_j-a_j)\). A fixed receiver offset can be
absorbed in both readings.

The target is the six by six identity. Every normalized
prediction column lies in the span of the constant vector,
the time vector and three coordinate vectors. Hence the
prediction has a nonzero left null vector. Divide by the
component of greatest magnitude, say j. Its j component
becomes one and all magnitudes are at most one. Applied to
column j of the target minus prediction it gives one. If every
normalized entry error is at most d, the six terms give
\(1\le 6d\). [Lean](FrontDelay.lean) checks this last step.
Some receiver therefore needs an error of at least one sixth
of its own two-label separation.

With labels as coordinates assign the six axes
\(\pm e_1,\pm e_2,\pm e_3\) to \(n_i\) and take
\(P_{ij}=2.75-0.5\, n_i\cdot n_j\). Every error is a quarter
of a write. This exclusion concerns the exact identification
of the calibrated first changes with directional point delays.
It leaves finite receivers, unresolved arrival intervals and
the dimension of physical space open.

## What if the detector knows the expected signal strength?

Repeat the [twelve original opening questions](DELAY_READER.md)
on the same histories. Each question masks five seams with
four parities disclosed. The twelve loop groups each read
eleven corners. The electric groups each read 35 closing
reports. Work with the saved [unit projections](delay_readings.json).
For label s let \(x_s\) be the measured projection and \(g_s\)
the predicted signed half gap. The hypotheses give independent
unit variance normal readings with means \(\pm g_s\) within
one comparison. The projected reader chooses the sign of
\(\sum_{s\le t}g_s x_s\). Its predicted success is
\(\Phi(\sqrt{\sum_{s\le t}g_s^2})\). Choose the first label at
which this reaches 95%, without seeing the outcomes. Score once
there. Keep a miss if no such label occurs through 44.

| Detector | Graph separation of group centres | First allowed label | Extra labels to 95%, median | Right | Wrong | Missed |
|---|---:|---:|---:|---:|---:|---:|
| Loop | 0 | 1 | 3 | 47 | 1 | 0 |
| Loop | 4 | 3 | 14 | 235 | 5 | 0 |
| Loop | 8 | 6 | 23 | 228 | 12 | 0 |
| Loop | 12 | 10 | 27 | 46 | 2 | 0 |
| Electric | 0 | 1 | 7 | 45 | 3 | 0 |
| Electric | 4 | 2 | 19 | 229 | 11 | 0 |
| Electric | 8 | 6 | 27 | 230 | 10 | 0 |
| Electric | 12 | 10 | 30 | 46 | 0 | 2 |

The first allowed label uses the nearest changed endpoint and
the nearest corner in the group, or the nearest end of a read
seam for a closing. The median covers resolved deadlines.
Varying each stored value by half a unit in the last decimal
place leaves every deadline and every resolved answer unchanged.
At separation 12 even the largest predicted success at label 10
is below 0.50000001 on both instruments, allowing that rounding.
The [opposite pair test](DELAY_HORIZON.md) gives a gap of 14
labels on each table of predicted deadlines. Its clock
consequence applies only if those deadlines count as arrivals.
The original decision rule uses observed evidence to choose
when to stop. These deadlines use the calibrated means alone.
Both share the same records with the [profile fits](PROFILE_FITS.md).

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_loom.front_delay
python -B -m model.candidate_laws.unison_loom.ideal_recognition
python -B -m pytest -q model/candidate_laws/unison_loom/test_front_delay.py
~~~
