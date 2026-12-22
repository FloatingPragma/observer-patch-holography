# Following one charge from home 0

**A receiver can follow one positive charge through 190
recorded closes and check its route with electric meters.**
A conditional chart in three spatial dimensions carries
that motion. A plane works too. On later comparisons a
rule using previous delays alone does better than either
chart. The measurements leave depth, expansion and
gravitational response open.

[The eight passages](CARRIERS.md) · [The 190-close chart and
later predictions](EXTENSION.md) · [What the finite order
can establish](ORDER.md)

## 1 · Whose records?

Home 0 receives the common survey at its seal on each complete
neutral L3 Shuttle settlement. The records include other
homes' reports delivered to 0. The survey is available only
after repair. The [earlier four-write comparison](../propagation/HOME.md)
asks what 0 can predict from just its own local instruments.
Those two experiments have different information available.

| Start and receipts | Active writes | Seal at 0 | Seal at 1279 |
|---|---:|---:|---:|
| [717002](../circulation/level3/receipts.json) | 4,388 | 4,436 | 4,432 |
| [818010](../circulation/level3_repeat/receipts.json) | 514 | 562 | 558 |
| [919006](../propagation/held_l3/receipts.json) | 1,717 | 1,765 | 1,761 |
| [1020040](../propagation/before_l3/receipts.json) | 4,128 | 4,176 | 4,172 |

[Delivery checks](surveys.py) match each manifest, native file
digest and receiver receipt to the [full runs](../REPLAY.md).
The law, preparations and measurements are unchanged. No
simulator field or choice of seed enters the spatial fit.
The checks at 1279 give an independent calculation from the
same events. They add no independent settlement.

One active write has modular reference interval
$\pi/(6\log 3)$ at its origin. A station label counts
those writes. Aligning labels for a chart is an additional
hypothesis. A path in the contact record and a signal
detected by an instrument are different observations.

## 2a · What instruments detect

| Question | Result |
|---|---|
| Can an isolated fair decision affect the next loop? | [Two of four histories](PHASE.md) resolve a response against zero. All four distinguish the orientation from its reversal. |
| Does it change another edge's electric reading? | The [direct electric test](ELECTRIC.md) detects the source change. The result elsewhere is inconclusive. |
| Does the loop response extend beyond ordered contacts? | [Raw tests](MISSED.md) are inconclusive. The calibrated phase law predicts a positive contrast. Allowing advance access to neighbouring loads removes the apparent gaps. |
| Does the charge leave a measurable trail? | On [three of eight passages](CARRIERS.md) the readings distinguish both a stationary pattern and reversal in the 16 planned comparisons. One clears both if the earlier 12 station tests share the error budget. |

The tests concern separate families on previously studied
histories. There is no common 1% guarantee across the project.
A tracked sign is a conserved discrepancy along a segment.
Identification ends at a meeting with another discrepancy.
There is no particle species or rest mass assignment.

## 2b · What geometry follows?

1. [Two selected 35-event orders](ORDER.md) need exactly
   three spatial dimensions in a flat causal chart, if
   absent paths mean spacelike separation. The supplied
   chart uses different anchor times. With a different
   dependency rule even three dimensions can fail.
2. [Range inequalities](RANGES.md) and [ordered clock
   comparisons](CLOCK.md) exclude reading the first available
   route as a fixed direct optical delay. Even arbitrary
   increasing local clocks do not repair the directed test.
3. [Waiting five or six receiving writes](WAIT.md) gives
   static charts for five stations on each training set.
   Both a plane and space attain the minimum.
4. [Extending the charts](EXTENSION.md) to the measured sign
   on 1020040 takes seven writes for timelike motion at
   every sampled close. The fixed growing chart fails even
   with unlimited waiting. A narrower control without
   coordinates covers every later arrival in the last test.

The finite order examples and the equal-rate charts use
different hypotheses. They cannot be combined into a claim
of one measured 3+1D continuum. The [optical implication](../propagation/FOCUS.md)
requires physical calibration of flux, stress and null
balance on the same apertures. An open comparison is to
measure arrival through the response of a detector to an
identified transfer and predict the change in a second
clock or range from that measured source.

## Replay

Use the four archive roots from [Shuttle replay](../REPLAY.md).
The individual reports give the commands and controls.
From the repository root run all of them as follows.
The numerical placement searches can return different
coordinates. The independent checks use the archived
integer certificates. Run Python with assertions enabled.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
x=../runs/shuttle-L3-717002
y=../runs/shuttle-L3-818010
z=../runs/shuttle-L3-919006
u=../runs/shuttle-L3-1020040
for name in phase electric missed ranges timing waiting carriers trail
do
    python -m "$p.$name" "$x" "$y" "$z" "$u"
    python -m "$p.audit_$name" "$x" "$y" "$z" "$u"
done
python -m "$p.debt" "$x" "$y" "$z" "$u"
python -m "$p.order" "$y" "$z"
python -m "$p.test_transit_order" "$y" "$z"
python -m "$p.rays" "$u"
python -m "$p.audit_rays" "$u"
python -m "$p.extension"
python -m "$p.audit_extension"
python -m "$p.later" "$u"
python -m "$p.later" "$u" --second
python -m "$p.audit_later" "$u"
python -m pytest -q model/candidate_laws/unison_shuttle/transit
~~~
