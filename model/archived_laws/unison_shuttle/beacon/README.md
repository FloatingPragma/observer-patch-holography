# What one recorded transfer predicts at distant detectors

**Observer 0 can identify the contribution of a moving double to
two kinds of readings on a fresh, fully settled L3 Shuttle sphere.**
The detector locations help predict the loop response. Travel over
the screen and travel through a ball remain indistinguishable in
this comparison. The final repair law is still open.

On a different sphere, [a double returns to 0 after 264
local writes](RETURNS.md). The electric readings distinguish
the recorded journey from its time reversal. The elapsed
interval gives a [range limit](RANGES.md) under stationary
reciprocal travel. None of the five surveys gives a second
return between the same stations from the same origin.

## 1 · The charge and the reports

At their last contact on write 2, homes 688 and 664 report a double
moving from 688 to 664. The [first eligible move](FRESH.md) was
selected from the transaction words. The rule, forecast code and
fitted curves were fixed before executing the settlement. The
[receipt](fresh_l3/receipts.json) covers all 4,905 active writes.
Home 0 has the shared survey at seal 4953. Home 1279 has the same
active reports at its own seal 4949. Each active write counts
$\pi/(6\log 3)$ on its origin's reference. The comparison assumes
alignment of those labels.

## 2a · What could have failed?

* **Charge and field.** Use the measured first opening differences
  and transfers through the preceding close to predict held electric
  opening means and four real loop components. In the [fresh
  test](FRESH.md), changing the sign or timing of the selected gain
  or dropping it worsens both forecasts at least 12 steps away.
  All other currents are given. This test addresses the response to
  one term in the forecast. An intervention could reroute later
  transfers as well. Home 0 needs the delivered reports for this
  result. Its three local channels alone do not resolve the effect.
* **Independent checks.** On four earlier surveys [a short timing
  comparison](TRANSFER.md) uses the measured turns and quiet targets.
  Two implementations agree on the [early responses](BEACON.md).
  The [late departure](PRECISION.md) at write 562 fails that
  numerical check. A reproducible list of charge movements can
  coexist with an unreliable field forecast.
* **Electric circulation.** [Closed rings](BALANCE.md) test what
  remains after removing arbitrary fixed edge offsets and local
  potential differences. The optical consequence requires a physical
  calibration of these readings and a stress response.
* **One journey, two signals.** A [direct detector comparison](PAIR.md)
  uses the loop measurements and the transaction words during each
  passage. Both the path and a separate circulation on quiet rings
  along its route are resolved on three of eight passages. Two
  survive the wider error allowance. This includes the late journey
  from 0, without relying on the failed forecast.

## 2b · Does the same signal supply a range?

[Local dependence](Support.lean) bounds how soon the conditional
prediction can change. The first resolved window also depends on
meter precision and pooling. The [spatial comparison](FRONT.md)
uses measured excess power and carries [detector errors](POWER.md)
through paired losses. On two held surveys all six spatial curves
beat elapsed time alone for loops. None distinguishes the arc from
the chord. Two [clock continuations](AGING.md) predict later
emissions worse than timing from each departure.

An independent [test of a proposed chart](CONE.md) allows new
positions for the reporters. [Seven path bounds](REFIT.md) still
contradict every fixed Euclidean placement in any dimension with
the stated initial waiting limit. Earliest paths can include
relays. The [charge returns](RETURNS.md) take time on the
observer's own clock. They can include wandering. The present
tests leave depth, expansion and physical gravity open.

## Replay

Use the [Shuttle environment, Collider revision and four original
archives](../REPLAY.md). Run from the repository root. The fifth
raw survey occupies about 305 MiB outside Git. Regenerate it only
in a new directory using the command in the comment. Keep the
archived `front.json` for the frozen test. A fresh optimization
can change its last digits.

~~~sh
p=model.candidate_laws.unison_shuttle.beacon
x=../runs/shuttle-L3-717002
y=../runs/shuttle-L3-818010
z=../runs/shuttle-L3-919006
u=../runs/shuttle-L3-1020040
f=../runs/shuttle-L3-1130007
# python -m "$p.fresh" ../large-defect-collider "$f"
for task in transfer audit_transfer early front pair audit_pair
do
  python -m "$p.$task" "$x" "$y" "$z" "$u"
done
for task in beacon precision cone refit audit_front
do
  python -m "$p.$task" "$u"
done
python -m "$p.fresh" "$f"
python -m "$p.audit_front" "$f"
for task in aging balance round audit_round
do
  python -m "$p.$task" "$x" "$y" "$z" "$u" "$f"
done
for receiver in 0 1279
do
  python -m "$p.returns" "$receiver" "$x" "$y" "$z" "$u" "$f"
done
python -m "$p.ranges"
python -m pytest -q model/candidate_laws/unison_shuttle/beacon
cd Lean
for proof in Support Station Balance Pair Range
do
  lake env lean "../model/candidate_laws/unison_shuttle/beacon/$proof.lean"
done
~~~

The offline tests use bundled small settlements, records of the
calculations and their hashes. Full measurement replay requires
the raw surveys. The two receivers check one history each time.
The second copy does not double the sample size.
