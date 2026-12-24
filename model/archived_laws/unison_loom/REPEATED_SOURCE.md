# Can the travelling clock distinguish a repeated kinetic delay?

**2a · It depends on the comparison.** At fixed circulations even
the repeated test has little power. With all locally allowed
transfers in the reference, the active signs challenge a delay
of one radian per kinetic unit. They allow zero. The electric
meters resolve the signed source in **both** comparisons.
The records come from Unison Loom. The final law has not been found.

[Reader](repeated_source.py) · [Checks](test_repeated_source.py)
· [Single increment](POLARITY_CLOCK.md) · [What the later flags add](POLARITY_HANDS.md)

The [local action test](LOCAL_RATE_SOURCE.md) changes the loop
and link update at increment 3. Here the electric field follows
the ordinary action throughout. Only the hand's central turn
changes in the alternative. One coefficient maps the source to
a log period ratio, the other to an angle. No calibration equates
them. The comparisons share a preparation.

## 1 · Keep the two sources separate

Receivers 0 and 319 compare the four level 2
[deliveries](manifest.json), manifest SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Use the [calibrated prefix](TRAVEL.md) through local write 52
or the earlier stop. Launch at every origin from write 2 through
the penultimate write of that prefix. Observe the increment at
the same origin in the following write.

At each launch supply the earlier gains and initial contrasts
by retrospective comparison. Rebuild the opening loads. Keep
the listener's contact tuples and comparison signs and those
of its immediate neighbours. Use the [consent and counting rule](polarity_region.py)
anew at each launch. In the first experiment also fix the three
exact circulations at their delivered values. In the second,
retain every compatible transfer, including changes visible
in the circulations. These define **different** signed sources.

For each admitted listener use the [kinetic difference](POLARITY_CLOCK.md)
\[
 S = D+v\cdot y,\quad
 D=(\|J\|^2-\mathbb E\|j\|^2)/12,\quad v=(J-\mathbb E j)/6 .
\]
J is the realized gain vector on the incident rings, j a competing
one. The field y includes the earlier field and the current loop
force with the current gains removed. The [two matrix recurrences](product_replay.py)
check that reading. The references use neither subsequent signs
nor a proper-time calibration.

| Booking | Admitted | Several J at fixed circulations | Several J locally |
| --- | ---: | ---: | ---: |
| L2-6093 | 15,139 | 261 | 6,619 |
| L2-7093 | 14,132 | 287 | 7,411 |
| L2-8093 | 10,435 | 234 | 5,451 |
| L2-9093 | 7,022 | 182 | 3,915 |

Of 61,440 possible launches, 46,728 pass the consent test.
The first launch reproduces the earlier 136 ambiguous origins
at fixed circulations. Test an added turn **only** on admitted
increments in the stated window. The other increments are left
unchanged by this comparison. Their physical energy is unknown.

## 2a · Check the source before comparing signs

Replace y by the average of this closing and the next opening
average less J. For \(z=S\), estimate the multiplier by
\(\sum z\widehat z/\sum z^2\). Repeat with \(z=S-D\) to remove
the directly supplied term. At each launch sum \(W=\sum_h z_h v_h\)
across listeners before squaring. The conditional numerator variance
is \(1.5\sum_t\|W_t\|^2\). The adjacent launches use disjoint
meter samples. Opening averages are independent of the contrasts
that determine the comparisons. The two rows and columns reuse
measurements.

| Reference | Full multiplier ± one standard error | Cross term alone |
| --- | ---: | ---: |
| Fixed circulations | 1.191 ± 0.163 | 1.007 ± 0.165 |
| All local alternatives | 0.979 ± 0.026 | 0.995 ± 0.027 |

## 2a · Score each sign once

A hand starts at preparation or reset and ends at the next trigger.
An exchange triggers both ends. The central turn precedes the
contacts and commutes with the port and link rotations. Thus each
increment contributes at its origin through the last write, even
if the hand then moves. Sum S **within** the interval to get Z
before evaluating its one sign. In a separate audit add each
home's [private seal sign](SEAL_RATES.md) after its last reset.
Those 1,280 signs are unavailable to the two receivers as a shared
panel. Pooling assumes the same central increment in delivery.

| Reference | Terms at active signs | Active signs exposed | Terms at seals | Seals exposed | Terms at late signs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed circulations | 783 | 601 | 89 | 65 | 92 |
| All local alternatives | 14,601 | 4,457 | 4,907 | 701 | 3,888 |

One interval contains up to 39 terms. The [checks](test_repeated_source.py)
reconstruct the partition by trigger addresses, replay a later
source by changing the gain vector and apply signed pulses directly
before every transfer to test the interval formula.

For age A use phase \(A\theta-\lambda Z\) with the
[sign analyser](CLOCK_FIT.md). First fix the L1 calibration of
0.5253441 radians per write. At \(\lambda=1\) the log likelihood
relative to zero on the active records is +0.442 at fixed
circulations and −11.451 with the local reference. At −1 the values
are −0.664 and −2.404. These use the same signs.

For fixed predictions p and q, multiply the sign affinities
\(\sqrt{pq}+\sqrt{(1-p)(1-q)}\) to get H. Equal-odds optimal
success lies between \(1-H/2\) and
\((1+\sqrt{1-H^2})/2\) from the two total variation bounds.
For each hand ending at a later active sign, use the
[overlap bound](POLARITY_CLOCK.md) \(|\cos(\lambda Z/2)|\)
as a lower bound on its affinity. This avoids replaying any
uncalibrated later link. Hand signs must be conditionally independent.

* At fixed circulations and unit delay, even including the seals and
  late hands gives at most 64.54% success.
* With the local reference the active signs alone give at least
  90.37% success. At one tenth the delay their upper bound falls
  to 59.01%.

## 2b · Could another common clock rate hide the delay?

Use all 7,425 active signs, including unexposed signs. Compare
every turn in one period and every \(\lambda\) from −5 to 5 to
the fixed native forecast \((\pi/6,0)\). Keep likelihood at least
0.01 times that forecast. Under a tested pair the reference
likelihood ratio has expectation at most one. These are nominal
99% outer regions per comparison, at least 96% together under
their respective models, without adjustment for exploring these
records.

Use the [rectangle bound](seal_rates.py) with coefficients A and
−Z. For half widths w and h the phase deviation is at most
\(Aw+|Z|h\). Bound the quadratic remainder, sum log tangent slopes
and maximize their linear part on the box. Split the turn 15 times
and the response eight times. The reader retains the numerical
allowances of the seal test. The projections below round outwards.

| Signs | Reference | Turn in radians per write | Response in radians per kinetic unit |
| --- | --- | ---: | ---: |
| Active | Fixed circulations | 0.5144 to 0.5352 | −4.024 to 5 |
| Including seals | Fixed circulations | 0.5213 to 0.5279 | −4.102 to 5 |
| Active | All local alternatives | 0.5148 to 0.5354 | −1.250 to 0.586 |
| Including seals | All local alternatives | 0.5215 to 0.5279 | −1.133 to 0.625 |

A value at the search boundary leaves the corresponding direction
unresolved. Adding whole turns to the common rate changes no sign.
The local reference challenges the specified unit delay across
rates. A smaller effect or a different source can remain. No
gravitational coupling, rest energy or independent physical duration
is assigned by this test.

Run `python -B -m model.candidate_laws.unison_loom.repeated_source`.
