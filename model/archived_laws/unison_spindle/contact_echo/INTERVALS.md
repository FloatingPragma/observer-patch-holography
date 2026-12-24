# Can the two hands separate the crossed events?

**Yes, on this repeated preparation.** At home 7 the two trips
end in the opposite order to their launches. The Spindle hand
measurements require at least 0.429 radians of additional angular
motion in the two intervals unique to the longer trip. At 78
they require at least 0.170 radians between the two relay
comparisons. These are bounds on motion of the instrument,
with no conversion to seconds.

[Results and replay digest](intervals.json) · [Reader](intervals.py)
· [Order proof](Crossed.lean) · [Tests](test_crossed.py)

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

### How to check every angle

For a sign after m openings the [reader](intervals.py) builds
\(f(x,y)=\sum_{k=0}^m a_k e^{-ikx}+b e^{-imy}\) from the
opening differences, transfers, resets and detector address.
The low phase acts on a plane in the triplet. The high phase
acts on the entire doublet. Each opening adds at most one
power of the low phase. The doublet phase commutes with the
other operations up to the final read. Thus \(|f|^2\) is the
sign probability. The [direct replay](../registration/replay.py)
uses the opposite endpoints, a different contact order and
matrix rotations to check the native, stopped and learned
probabilities through the first 48 reports.

For a square of half-width r around a trial pair, the change
of \(|f|\) is at most \(r(\sum k|a_k|+m|b|)\). This follows
by the triangle inequality and the unit speed of the complex
exponential. Add \(10^{-8}\), intersect with [0,1] and square
to enclose each probability. The best binomial likelihood on
that interval takes the observed fraction clipped to the interval.
The product of these separate maxima bounds the likelihood
for one common pair. Discard a square only if the log likelihood
advantage over this bound exceeds \(\log 200+10^{-6}\).
Split surviving squares down to side \(2\pi/2048\). The output
gives the projections as inclusive endpoints in units of this side.
These are outer bounds. A combination of the projected angles
need not fit.

### Results on the repeated contacts

The two deliveries agreed on every repeat. All 18 native
probabilities lie inside the respective intervals. The table
gives lower bounds in radians rounded down. The common rate
assumption plays no part in this table.

| Station and reports | Spindle | Loom |
|---|---:|---:|
| 7, after 22 through 27 | 0.249 | 0.028 |
| 7, after 27 through 38 | 0.209 | 0.230 |
| 7, after 38 through 41 | 0.180 | 0.122 |
| 78, after 35 through 37 | 0.170 | 0.041 |
| 7, whole longer trip | 0.650 | 0.381 |
| 7, difference between trips | 0.429 | 0.150 |

For example, the hand starting at 7 on report 24 reaches 78
and gives 39 positive answers in 192 Spindle repetitions.
The stopped probability is about 0.01169. The interval for
the observed probability is [0.1223, 0.3051]. After report 39
the next hand from 7 reaches 5. There is one positive answer
in 192 against a stopped probability of about 0.15136. These
two signs alone supply the bounds on the outer intervals.
For the whole trip also include the sign covering reports 25
through 34. That sign cannot split the motion at launch 27.

**If the phases are constant**, the joint test confines the
Spindle plane angle to [0.3160, 1.1045] and the doublet angle
to [1.2363, 1.6752] radians per opening on the stated domain.
On Loom the corresponding bounds are [0, 0.1627] together
with [6.0224, 2π] for the plane and [0.2239, 0.6290] for the
doublet. Thus the same contacts distinguish the phase pairs
under this model. Adding whole turns preserves the probabilities.
The test leaves that ambiguity and variable rates open.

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

## Replay

Use the [same Collider and control folder](CROSSED.md#replay).
The design at `4191324cd` precedes generation. Verify both
receivers on each replay. The sign counts use only delivered
records. A separate provenance check reproduces the detector
draws and checks every sign through report 47. The digest takes
the raw bytes of each manifest SHA-256 in order of repeat,
Spindle followed by Loom.

~~~sh
p=model.candidate_laws.unison_spindle.contact_echo
python -B -m "$p.intervals" temp/hands temp/control --generate "$LDC" --workers 4 --out temp/hands.json
~~~
