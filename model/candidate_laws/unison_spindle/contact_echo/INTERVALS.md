# Can the two hands separate the crossed events?

## 1 · One fixed sequence of contacts

Take the original [two returns](CROSSED.md) at L2-4286093,
setting 1110. Use the same contacts, input draws, loops and
closing readings. Change only the hand detector stream. Use
192 new complete settlements of each law in the standalone
Collider, with hand streams 638000 through 638191 on Spindle
and 637000 through 637191 on Loom. Require exact replay, the
two deliveries at 0 and 319 and the original transaction and
field files. These are repeated hand measurements under one
preparation. Keep the two laws separate.

## 2a · What the receivers can measure

**First allow the rate to change on every opening.** Can a
reader distinguish each of four intervals from a stopped hand?
The [clock reader](../clock.py) gives the probability of a
positive sign. After a read the hand starts again in the
same state for either answer. At a crossing it can move through
several homes. The next sign is read where it ends up.
Use only signs whose full interval from reset lies between
the two named events. Reports start at zero.

| Station | After contact | Through contact | Last report of each complete sign | Where read |
|---|---:|---:|---|---|
| 7 | 22 | 27 | 23, 24 | 6, 78 |
| 7 | 27 | 38 | 35, 38 | 78, 6 |
| 7 | 38 | 41 | 39, 40, 41 | 4, 5, 5 |
| 78 | 35 | 37 | 36 | 73 |

At 7, one further sign at 4 covers reports 25 through 34.
It lies inside the longer trip and crosses the second launch.
Use it only for the test of constant angles and the total
over the longer trip. At 78 the sign covering 37 and 38
would go beyond the interval. Leave it out.

Use simultaneous two-sided Clopper–Pearson intervals, error
0.002 per sign for nine signs on each law. Compare each
with the probability calculated with all free turns removed
during that sign, keeping pulses, transfers and analysis fixed.
Also check the native forecast on all 18 signs. This selection
uses the original transaction record, calibration and calculated
contrasts. Withhold all new signs until scoring.

**How much rotation is needed?** If the stopped probability
is \(p_0\) and a possible probability is \(p\), the total angular
motion of the free turns in pure-state ray distance must be at
least

\[
 \left|\arcsin\sqrt{p}-\arcsin\sqrt{p_0}\right|.
\]

Indeed, resolve the two final unit vectors along the positive
answer and its complement. Cauchy–Schwarz bounds the absolute
overlap by \(\sqrt{pp_0}+\sqrt{(1-p)(1-p_0)}\). Its arccosine
is at least the displayed angle. The fixed contacts preserve ray
distance. By the triangle inequality each extra free turn can
increase the separation from the stopped history by at most
the ray distance the turn moves the hand. Minimize over the
confidence interval and add the bounds for disjoint reset
intervals. Unobserved turns can contribute zero to this bound.
Changing the preparation, contact action, analysis or reset
would require another comparison.

**Then test one common pair of angles.** Give the triplet
plane and the doublet independent phases in \([0,2\pi]\)
per opening. Include all nine signs. For each law compare the
likelihood of each pair with the forecast using [angles learned
on other starts](../registration/learned.json). Keep every pair
for which the forecast is less than or equal to 200 times as
likely. The expected ratio under the tested pair is at most
one, including when some outcomes have zero probability.
Thus a true common pair is lost with probability at most
0.005 per law. Bound the likelihood on boxes and retain
unresolved boxes. Check the stopped and native calculations
by a second implementation. The combined allowance for this
experiment is 0.046 under independent hand draws and the stated
repeatable apparatus. Use double precision with numerical slack.

## 2b · From hand movement to a clock comparison

The two trips start and end at the same appointment at 7.
One free turn occurs before each three-contact sequence.
The extra intervals of the longer trip are the first and
third rows. If their readings require motion, this excludes
a stopped hand on those intervals even allowing the middle
interval to vary. The fourth row separately tests the relay.
A positive angle measures a change distinguishable by this
apparatus. To infer a proper duration requires a relation
between this motion and independently calibrated time.
Direction, speed and path delay remain separate questions.
