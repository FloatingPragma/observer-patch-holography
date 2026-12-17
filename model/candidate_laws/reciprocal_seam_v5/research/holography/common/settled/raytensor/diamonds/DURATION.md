# Can a single running clock time the report and the service?

[Registration](PLAN.md) · [Programme](duration.py) · [Counts](duration.json) · [Checks](test_duration.py) · [Action and proposed units](../ACTION.md)

## Two intervals on the same enrollment

D records the result of a fair opportunity. H and Y compare
a charge before and after the opportunity. On separate copies H
and Y instead time the two exposures of an accepted source report.
Their measured phase advances give an upper bound **1.414** on
the duration of the exposures in central radius units, if one
constant converts both phase advances to time and a completed fair
service takes log 2 on average in those units. The source conversion
uses **π²/log 2 = 14.23883**. Thus those assignments cannot all hold
with these endpoints.

Use the ten [named homes and initial record](PLAN.md). These are
controlled continuations in v5. Follow the [charged clock](../clockpath/README.md)
with TH exchange off and all nine internal fields retained. At
the first pulse H holds the positive unit charge, Y a neutral
single. Read a hit when Y has the charge after the second pulse.
The charge travels through no other home. Both hands of this
clock are read on fresh matched copies.

* **Fair service.** Start one neutral at D among vacancies. Split
  the charge, take one DB turn, pulse again and read both D and Y.
  D succeeds if the neutral is there. The four counts give both
  hits, D alone, Y alone and neither. Use all four. Independently
  ranked misses before D's first success give a Poisson number of
  record highs with mean log 2 by the [service law](../returnpair/README.md).
  The D answer is sharp after each attempt. A direct retry from
  either seat remains fair. In a second implementation two further
  coherent DB turns restore D after a miss before trying again.
* **Accepted report.** Send each of the [three source alternatives](../../scatter/ECHO.md)
  through the 54 visits of the centre delivery. On arrival split
  the charge, expose DB and AC together and then XZ and UT together,
  pulse again and read Y. Compare with a reversed pair of banks,
  simultaneous banks and a pair followed by four extra DB turns.
  The four programmes have the same final action on the code
  up to a common phase. The clock distinguishes their durations.
  The control with no exposures measures the pulse contribution.

## A phase from the terminal answers

On the invariant block for these programmes, the [generator check](../clockpath/probe.py)
gives the sum of the source generator on eight seats and this
two-place term on H,Y,

    diag(4,5)/108 + pulse × k(I−X),        k = π/4.

X interchanges H and Y. The TH and HY fields are −2 and 0 at H
and −2 and −1 at Y. The charge effect is therefore scalar on the
whole arrived code, including superpositions. Intervening source
operations leave the fringe intact. The [Collider check](return.mjs)
applies the release gate and removes duplicate spectator phases
when composing simultaneous disjoint exchanges. A separate
calculation exponentiates each whole matching. The source part
has price 2k on odd pairs relative to even pairs. The four odd
projectors commute, so exposing them in either order or together
gives the same terminal code. Four repeated DB turns add 8k = 2π
on its odd projector.

For a hold of n intervening matchings put d = 1/216 and
w = √(k²+d²). The single pulse transfer probability and the two
diagonal pulse phases give

    l = (k sin w / w)²,          φ = 2 arctan(d tan w / w),
    P(Y) = 4l(1−l) cos²((φ+n/108)/2).

Copying the charge between pulses removes the cross term and
leaves 2l(1−l). The [independent check](test_duration.py) compares
all settings to this formula. The reader uses only occupation
frequencies. It bounds 4l(1−l) from a single pulse and inverts
the cosine on (0,π), then subtracts the zero-hold interval. The
stated electric fields and exposure range fix this branch. A
terminal hit alone cannot determine a sign or winding.

| Between the pulses | Phase advance in radians, outward bounds |
|---|---:|
| First fair opportunity | [0.0091335, 0.0093861] |
| Simultaneous banks | [0.0091334, 0.0093861] |
| Both banks in order | [0.0184064, 0.0186314] |
| Reverse order | [0.0184063, 0.0186316] |
| Four extra DB turns | [0.0554608, 0.0556514] |

The table encloses all three code columns on the source trials.
There are 2⁴⁶ simulated trials per question in grouped draws. Use
√(32/(2N)) + 10⁻¹¹ on each frequency, including the first
opportunity's Y marginal. The numerical allowance covers rounding
of the input probabilities. Under the independent sampling law the
union bound for at most 25 frequencies is 50 exp(−32).

## Which identification fails?

Write h for the first advance, b for the two-bank advance and C>0
for their proposed common conversion in central radius units per
radian. Suppose the phase clock runs through every attempt, later
operations cost nonnegative time and D's statistical service
duration equals its mean elapsed time. Then Ch ≤ log 2. Hence

    Cb ≤ (log 2) b / h < 1.414.

The bound uses the unrounded intervals. It gives the service every
advantage by allowing all retries to take zero time. If each attempt
takes the same phase h, the mean number of attempts is two. The
reset protocol adds two turns per miss with mean one miss. With
no other costs these two clocks give Cb = log 2 and (log 2)/2
respectively in the exact gate calculation.

**Changing the endpoints.** The [earlier receipt](../clockpath/receipt.json)
starts the first pulse *before* delivery. Its two-bank record gives
[0.51833, 0.51872] radians relative to the zero hold above. Using
the earlier pulse calibration and √(25/(2 × 2³⁴)) on its two
frequencies adds an exception at most 4 exp(−25). With the same
two retry conventions the duration including delivery is in
[19.139, 19.683] or [9.569, 9.842] respectively. These are
separate experiments at the same opening.

This test leaves room for a different contact between the two
clocks, an independently measured controller time, or a different
event delimiting a report. A Poisson count of rank records alone
does not measure elapsed time between the pulses. Neither the
[central geometric identity](../centred/README.md) in its stated
units nor an arbitrary source duration is excluded. The comparison
identifies a specific obstruction to using the same clock to set
those units and to read a rest frequency.
