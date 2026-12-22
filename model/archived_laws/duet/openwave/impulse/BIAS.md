# Does the price favour a refund over a paid step?

Duet L0 · 1 and 2a · 22 December 2026

**Once both choices are funded and both participants approve, a
refund has no extra advantage over a hold.** On 16,943 such contacts
the fair choice gains 13.66 natural log units over an alternative
that favours refunds at the measured price scale. Most information
comes from the unit payments. The larger bills alone resolve neither
direction of the proposed bias.

[Reader](bias.py) · [Counts](bias.json) · [One-step argument](../RECOIL.md).
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.impulse.bias
~~~

## What the participants compare

Use two earlier **free** experiments. Neither is the preparation of
[the prescribed return comparison](WORD.md).

* The [low-reserve release](../free_age/README.md) starts opposite
  signs at 0 and 1 with three spare halves. The sign at 0 starts on
  the ground ray. The other hands start on ray 4. Use every offer
  through cancellation, 806,997 in 6,144 trials. The two subsequent
  follow-up readings are outside this window.
* The [work experiment](../calorimeter/README.md) starts two
  opposite pairs, with four choices of the second pair and both
  orientations. Every reserve is 19 and the hands use the ordinary
  opening. Keep all 524,531 offers through the settled survey,
  across 24 trials.

Mark a common load offer between a sign and a single. Both must
report ready, adding one tick to each local clock, and the floor
must allow either choice. Count the approved hold as well as the
transfer, including on the way back. Each participant can match
the sign, incoming edge, price, setting and change of load to that
shared contact. No conversion between the clocks enters the test.

Before using the choice, price the **possible** move. For a gain
$f=±1$ at the lower home on an edge reading $e$, the cost is
$C=1+2ef$ whole units. Each participant would pay $C$ halves after
the exchange. The same test of affordability applies even to a
hold, which pays zero. The reader reconstructs loads, edge reports
and prices from earlier events, including reserve transfers and face
payments. It checks the two actual prices on the low-reserve archive
and each net bill and every face report on the high-reserve archive.
Only the presence of receiving instruments is checked. Their work
and phase values are never used.

| Possible cost | Low holds | Low moves | High holds | High moves |
|---:|---:|---:|---:|---:|
| −3 | 0 | 0 | 9 | 12 |
| −1 | 4,001 | 3,895 | 209 | 220 |
| 1 | 3,841 | 3,895 | 378 | 416 |
| 3 | 0 | 0 | 37 | 28 |
| 5 | 0 | 0 | 0 | 2 |

In the low-reserve experiment every excursion must return before
the pair can cancel. The initial sign at 0 leaves 3,893 times and
the other sign twice. Thus the identical numbers of paid moves and
refunds follow from the stop. The holds supply the extra comparison.

## Test over the whole stopped history

The two settings have equal probability. Readiness precedes either
action and is independent of the setting. The floor condition is
common. These facts give the fair conditional probability on the
unchanged [instrument](../../SPEC.md) for arbitrary prior records.
This test cannot distinguish biases affecting the frequency of an
address, both choices together or later admissions.

Consider the alternative rate law at an eligible contact

$$
P(m=1\mid C,\text{prior records, address, approval})
=1/(1+\exp(\kappa C)),
$$

where $m=1$ means movement, $m=0$ a hold. Positive $\kappa$ favours
a refund and penalizes an added cost. The comparison value $1/16$
is the native [price slope](../free_age/PRICE_CALIBRATION.md)
per work unit. Using that slope for these odds is a test hypothesis.

For fixed $\kappa$, divide the fair probability by this alternative
probability at each eligible outcome. Add the resulting log ratios

$$
G(\kappa)=\sum\big[\log\cosh(\kappa C/2)
             +(2m-1)\kappa C/2\big].
$$

On the alternative, the next ratio has conditional expectation one.
Reveal address, approval and affordability before revealing the
setting for this calculation. On every skipped offer use factor one.
The product is a nonnegative martingale, even when earlier choices
influence the later eligible prices. Under this fixed alternative the
chance of ever attaining 100 is at most .01. Both stopping rules are
allowed. The calculation requires neither independent contact counts
nor conditioning on how many refunds the future will contain.

| Records | G(+1/16) | G(−1/16) | Values retained at 100 to 1 |
|---|---:|---:|---:|
| Low | 12.63 | 2.63 | [−.07317, .03222] |
| High | 1.03 | .97 | [−.13538, .13341] |
| High with absolute cost above one | −.41 | 1.21 | [−.15814, .28995] |
| Pooled, common slope | 13.66 | 3.60 | [−.06738, .03094] |

Bounds are numerical inversions of the convex log ratio at the
recorded end. The 99% guarantee applies to each fixed comparison
plan. The panels overlap. This retrospective reading supplies no
simultaneous coverage across panels or a new independent sample.

The outcome confirms a consequence of the fair settings. It leaves
room for pressure through the reserve floor, the duration to approval
and the receiving detector. The [stop payment](../STOP_ENERGY.md)
and [additive conservation test](../ADDITIVE_WORK.md) leave no
extra measured kinetic bill in those comparisons. A contact choice
alone has no calibrated momentum, distance or inertial frame.
