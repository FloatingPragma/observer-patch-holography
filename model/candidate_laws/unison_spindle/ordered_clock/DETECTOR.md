# Can receivers locate a clock signal within a hand?

**With a second analyser they can rule out every turn
confined to the far side of one crossing, under the stated
calibration.** With the ordinary analyser a turn on
either side gives the same sign probability there. A
separate test uses the other 1,728 ordinary signs. The
experiments concern Spindle on one Level 2 preparation.
The final law remains open.

[Detector plan](DETECTOR_PLAN.md) · [Settings](detector.json)
· [Readings](contrast.json) · [Placement plan](TURN_PLAN.md)
· [Counts and limits](bands.csv) · [Tests of placement](placement.json)

## 1 · What crosses?

Receivers 0 and 319 compare the same deliveries on
[L2-4286093, setting 1110](../contact_echo/CROSSED.md).
On the return from B37 to A41 only [one complete
reading](README.md) fits. Home 66 resets after B37.
Its hand sees three pulses. The last comparison B38
carries the hand to 78, where the sign is read and the
hand reset. B38 denotes contact 66 with 78 in their third
slots of report 38, counting reports from zero. The
comparison gives an order within the records.

Let $s$ be the reset ray, $U$ the three port pulses and
carry in order, and $R(t)$ the free turn of Spindle.
The ordinary forecast uses $UR(\pi/6)s$. A delayed
apparatus uses $R(t)Us$ instead. For the ordinary analyser
the probabilities on either end of the delayed interval
are 0.209735 at zero and 0.368678 at $\pi/6$. The forecast
0.326999 lies strictly between. Continuity guarantees a
match. The [chosen angle](detector.py) is 0.35510247
radians to eight decimal places. Both signs reset to
the same ray. No later reading can separate these two
settings from its dependence on that hand.

With the original analyser and draw stream 638 the delayed
apparatus reproduced all three original files byte for byte
over 91 reports. This alternative changes one advance on a
selected preparation. It supplies no common replacement
for Spindle on other settings.

## 2a · Which reading separates the placements?

Write $b$ for the triplet of $Us$ and $a$ for the real
invariant axis. After any late turn the triplet has form

$$
e^{-it}b + (1-e^{-it})a(a^\dagger b).
$$

Use the normalized ray proportional to
$(a\times\overline b,0,0)$ as the positive analyser.
Its covector vanishes on the whole displayed span by
[bilinearity](Ordered.lean). The doublet has zero weight.
This detector is a supplied change of basis at just this
one sign. It uses the previously recorded setting. The
[alternate calculation](contrast.py) exponentiates each
Hermitian port generator and rebuilds the carries by a
second field update. The two transfer matrices agree
entrywise within $5\times10^{-12}$. Summing the absolute
amplitudes from the three eigenspaces bounds the residual
amplitude below $10^{-8}$ in that numerical check.

| Timing | Forecast | Positive | 99.5% exact interval |
| --- | ---: | ---: | ---: |
| Ordinary opening | 0.017538 | 6 of 256 | [0.00523, 0.06394] |
| Delayed until after B38 | 0 | 0 of 32 | [0, 0.17075] |

The two intervals use independent hand draws conditional
on the settings. Their simultaneous coverage is at least
99% by a union bound. The ordinary opening clears the
specified false positive allowance of $10^{-6}$. The delayed
control is consistent with zero. Its upper limit is wide.
The exclusion relies on the calibrated null across the
whole orbit. The two counts alone cannot establish that
calibration or resolve a difference of rates.

With the same reset, pulses, carry and analyser, compare
the actual history with one omitting the free motion up
to and including B38. Allow identical arbitrary free
motion afterwards in the comparison. The latter history
predicts a dark outcome. By the [binary angle
bound](METHOD.md), the sum of rotations in ray distance
through B38 is at least

$$
\arcsin\sqrt{p_\mathrm{low}-10^{-8}} -
\arcsin\sqrt{10^{-6}} > 0.0714\ \text{radians}.
$$

Here $p_\mathrm{low}$ is the unrounded lower endpoint.
The subtraction inside the first root allows for numerical
error. The bound assumes a repeated fixed response, the
stated unitary model and detector calibration. A changed
pulse or generator can invalidate it. It makes no claim
about how much motion follows B38.

## 2a · Can one turn per hand explain the ordinary readings?

Keep every sign through report 47 except the one above
(index 1568 from zero). Both answers reset the hand.
The other settings and their response laws stay fixed
in the two detector arms. Ask whether **each** hand can
have its own arbitrary turn between its reset or preparation
and its sign. The turn can have independent phases on
the triplet plane and doublet. This permits any winding
of the calibrated Spindle generator. We even allow a
turn between the pulse and carry of a crossing.

For a proposed gap propagate the start ray forward to
that gap and the analyser back to it. Resolve their
overlap into three contributions from the fixed axis,
the plane and the doublet. With lengths $d_j$, write
$S=\sum_j d_j$. The triangle inequality and aligning
the phases give the full range of probabilities

$$
[\max(0,2\max_j d_j-S)^2,\ S^2].
$$

For the lower endpoint the three vectors either close
a triangle or the largest exceeds the sum of the others.
All gap intervals contain the stopped probability. Take
their outer limits, including mixtures, and allow another
$10^{-8}$ on each side. The [calculation](placement.py)
checks every stopped forecast. A [reverse trace](test_ordered.py)
walks back from the receiving home in local slot order
and inserts three different phase settings at every gap
of each informative hand. Its limits agree within the
allowance. This is a numerical cross-check.

### Decisions on the original analyser

Use the [planned tests](TURN_PLAN.md) with risk $1/1200$
for each of twelve comparisons. For a sign whose Spindle
forecast lies outside the allowed band, count the outcome
favoured by that forecast. Denote the forecast by $r$
and the greatest allowed probability of this outcome
by $q<r$. For probability $p\le q$ the expected likelihood
ratio for one draw is

$$
p\,r/q+(1-p)(1-r)/(1-q)\le 1.
$$

It increases with $p$ and equals one at $q$. Under the
specified independent draws this bound holds for the
product. A log ratio above $\log 1200$ excludes that
placement at the stated risk. Use this rule for a turn
restricted to the close or to the last opening. There
are 63 and 46 informative signs respectively.

For an unrestricted single location only four signs
remain informative. All favour a positive answer. Reset
$-1$ denotes initial preparation. The limits below round
the padded maximum up to the next millionth.

| Index | From home, reset | To home, read | Maximum | Forecast | Weight | Fresh positives | Combined positives |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 738 | 312, −1 | 315, 9 | 0.807083 | 0.83130 | 2 | 249 | 490 |
| 1298 | 93, 3 | 95, 25 | 0.716672 | 0.75174 | 2 | 212 | 440 |
| 1619 | 224, 39 | 176, 41 | 0.640473 | 0.65092 | 1 | 177 | 373 |
| 1722 | 18, 31 | 19, 47 | 0.158711 | 0.20309 | 3 | 64 | 132 |

Use the upper tail of the weighted positive count,
including equality. The weights come from the forecast
and the allowed limits alone. Since each weight is
positive, the tail is largest at the four maxima. Sum
the four binomial laws by convolution. For a second check,
round those maxima up as in the table. At sample size
$n$ the generating polynomial is $g(x)^n$, with
$g(x)=\prod_i(1-q_i+q_i x^{w_i})$. The [integer
calculation](integer.py) clears the denominators and
uses $g f'=n g' f$ for $f=g^n$ to recover the coefficients
exactly. Both calculations give the same decisions.

| Repetitions | Close log ratio | Last opening log ratio | Weighted count | Upper tail with rounded limits |
| --- | ---: | ---: | ---: | ---: |
| 288 detector runs | 379.29 | 400.99 | 1291 | 0.00079426 |
| 576 including earlier Spindle | 785.07 | 840.15 | 2629 | 0.00000000969 |
| 288 Loom | −1344.37 | −1219.76 | 671 | 1.00 |
| 48 stopped | −299.57 | −191.89 | 113 | 1.00 |

The detector runs narrowly clear the planned tail cutoff
of 0.00083333. The combined sample includes them and gives
a stronger exclusion. The two samples overlap. The earlier
signs come from work on this same preparation. The test
on the remaining detector signs was specified during
generation, before counting those outcomes. The risk
budget covers these twelve comparisons. The two analyser
intervals above have their own budget.

## 2b · What can the two receivers agree on?

On unchanged signs in this experiment, allowing one free
rotation anywhere on each hand fails even if the angles
and gap can vary across hands. In the fixed instrument
model at least one of the four readings needs motion
distributed across operations. The two controls give no
such exclusion. The four readings alone do not localize
the motion on the return via B38. That conclusion requires
the second analyser at 78. A different preparation, pulse
calibration, generator or correlation of the detector
errors needs a separate test.

These constraints come from repeated comparisons on one
setting. They leave the durations between meetings open.
For ranging, a conversion from these phases to independently
measured local intervals has to predict other signal returns
on the same apparatus.

## Replay

Use the [same three archives](README.md#replay) and clean
Collider checkout. The [instrument](detector.mjs) changes
only the indicated turn or analyser or both. Each full
settlement runs twice to consent. The [reader](contrast.py)
checks the three files, both deliveries, all triggers and
each sign against the draws through report 47. The draws
serve only for replay checks. The SHA-256 of the concatenated
raw manifest digests in index order 0 through 288 is
`b97547817dd2ae5f1e59f29ceb6decee0db659ad29b18366d9da725071a2dc12`.
The [placement reader](placement.py) also checks the
manifest digests against the saved results. Compare the
fresh contrast result with [the saved one](contrast.json)
before running that reader.

~~~sh
p=model.candidate_laws.unison_spindle.ordered_clock
python -B -m "$p.detector" temp/pivot "$LDC" --workers 4
python -B -m "$p.contrast" temp/control temp/pivot --workers 4 --out temp/contrast.json
python -B -m "$p.placement" temp/control temp/hands temp/ordered temp/pivot --workers 4 --table temp/bands.csv --out temp/placement.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/ordered_clock
lean model/candidate_laws/unison_spindle/ordered_clock/Ordered.lean
~~~
