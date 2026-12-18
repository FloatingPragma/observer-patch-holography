# Can a single home compare the field with its hand?

**2a · Yes for a mean drift on the longest histories.** On the 2,025-write
Unison Arc history, homes 0 and 5119 obtain 0.3355 and 0.3341 from their
own side reports. Both intervals include the step 1/3 used in the law.
The field also carries information about the sign on a private hand.
The single-home integral below loses the phase on long waits.

Use all 20 settlements and both receipts of the [no-pulse comparison](README.md).
The [readings](local.json) bind each run, the two addresses and the active
digest. Unison Arc is the reference law. The final law has not been found.

## A local test that allows incoming waves

Closing a triangle to [forecast its fields](README.md) removes the forces
from its neighbours. Instead observe the triangle **during** each drift.
Take the three corner rates $Y$ and the differences $X$ of closing and
opening side readings. Use the mean of the two opening copies. For the
three corners let $B$ give the signed side differences in increasing
corner order with the [declared gains](../../geometry.py). The gains
are a calibration input. They require no estimate of the motion outside
the triangle.

Let $p$ denote the unknown three rates before meter error. For a common
drift step $h$ the [meter rule](../../../candidate.py) gives

$$
Y=p+\epsilon,\qquad X=hBp+B\zeta+\nu .
$$

At precision $s$ the three noise vectors are independent centered
Gaussians with scalar variances $1/(2s),s/2,2/s$ respectively. This
uses equal variances for the closing side report and the opening mean.
The opening contrast sets the allocation. It is independent of the
mean. Conditional on the allocation history, including the stop, these
errors are fresh at each drift. The argument permits $p$ to depend on
the earlier errors. It requires the Arc instrument and a schedule that
does not select the fresh errors.

Write the two nonzero singular directions as $B=U D V^T$. For the
[local reader](exposure.py) take the signs $w$ of the preceding
$V^T Y$, choosing plus at zero. From the second write onwards form

$$
x=w^T D^{-1}U^T X,\qquad y=w^T V^T Y.
$$

At the true step the residual $x-hy$ contains no $p$. Given the
past it is centered normal, with variance
$2\operatorname{tr}(D^{-2})/s + s + h^2/s$.
Only the squares of the two signs enter. Thus the conditional law is
constant and the residuals are independent. Using signs from the
current rate instead would spoil this argument.

For the other instrument take $X$ to be the change of the three
[pin readings](../../law.py). Set $B=I$ and replace $h$ by $a=mh$,
where $m$ is the pin gain. The drift noise is now $m\zeta$,
so the residual variance is $3(2/s+m^2s/2+a^2/(2s))$.
All three directions contribute. The
instrument reads the product directly, without a chart. The
instruments share rate errors and recoil.

For either slope $b$ invert the two-sided Student test

$$
(\bar x-b\bar y)^2 \le t^2_{N-1,1-\alpha/2}
\operatorname{var}_{N-1}(x-by)/N .
$$

Here $N$ counts projections and the variance uses divisor $N-1$.
No meter variance enters the reader. A short or weak run can leave
the entire line or two rays. The JSON uses null for an infinite end.
Report the ratio of sums as a point estimate where defined. It may
be unstable. With $\alpha=0.05/80$ the sets cover the 80 slopes
jointly with probability at least 0.95 under the stated instrument.
The coverage concerns hypothetical repeats of this procedure.

On L4-3805 the side sets, rounded out, are [0.32979, 0.34154] and
[0.32844, 0.33978]. The pin sets are [0.00417, 0.02238] and
[0.00923, 0.02337]. These are readings of a calibrated drift and
a restoring channel, respectively. A shared physical duration would
need a separate relation to transported standards and motion.

## Predict a sign without feeding the count to the clock

Every home can also integrate its own observed changes. For each
write let $v$ be the three differences of reported endpoint rates,
in the same orientation as the sides. Use the raw $X$ of the first
instrument. Add $v^TX/(v^Tv)$ limited to $[-1,1]$ to an accumulator.
Add zero for zero speed. At each sign read compare the accumulator
with its value at the preceding sign read. Include the current drift
and exclude the preceding read's drift. This clock uses all local
reports in the interval. Its sampling depends on the active protocol.

For a change $I$ in the accumulator and home parity $j$, the forecast
probability of plus is $[1+0.99\cos(b I+j\pi/2)]/2$.
On the first settlement per level minimize squared probability error
over the 513 equally spaced $b$ from 0 to $\pi$, taking the smallest
in a tie. Fit the same way after cycling the three side addresses
and separately with the actual wait as input. For a reversal use
$-I$ with the original field calibration. The [comparison](local.py)
holds these choices fixed on three other settlements at each level.
It scores the signs after delivery. No claim of early signaling follows.

| Level 4 | Intervals | Field | Cycled | Reversed | Count |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2805 | 178,316 | 0.199 | 0.277 | 0.341 | 0.127 |
| 3805 | 115,978 | 0.211 | 0.276 | 0.341 | 0.136 |
| 41005 | 118,550 | 0.207 | 0.275 | 0.338 | 0.130 |

Entries are mean squared probability errors. The field beats cycling
and reversing on all nine level 2 to 4 histories. The count beats
the field on all nine. At level 4, waits of 2 to 12 give field errors
from 0.166 to 0.180. Above 12 the errors exceed 0.32, worse than
assigning probability one half. Over all intervals the field loses
in log score to the best constant per home on each test history.
The field integral cannot replace the count clock at this precision.
The [interval comparison](INTERVAL.md) tests the stronger claim
that the private hand runs at constant frequency in modular time.
