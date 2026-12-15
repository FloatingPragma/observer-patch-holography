# Weighing a charge that reaches a different box

**2a · Each receiver obtains a positive rest price from
work on a single bank.** The price predicts a third
work reading and spin-sensitive arrivals in a separated
receiving box. The two signs of charge travel in opposite
directions. Narrowing the energy spread of the source
erases the resolved direction while preserving the
price reading.

[Design](PLAN.md) · [Meter comparison](POINTER.md) ·
[Unitary and work balance](WORK.md) · [Price bounds](PRICE.md) ·
[Delivery, turns and exchange](ARRIVAL.md)

## Who does the weighing?

S rotates two prepared modes between filled banks L
and R. Each bank has its own neutral store. The stores
pay for the actual changes in their banks. Their input
profiles use a calibrated work unit and have no copy
of the charged spectrum. The [matched source](../WORK.md)
is a separate construction.

L and R record the direction of transfer or a neutral
outcome. On fresh copies they compare the local work at
two longitudinal pitches. Either side can use this
difference alone with a travelling neutral calibration.
A second estimate uses the fraction of forward transfers.
The holdout uses neither calibration pitch. It measures
the work, electric response and flight of the same
released mode on identically prepared copies.

Each holder counts from its matched release, including
waits. For n internal pairs take T = 2ⁿ such counts and
a periodic array of side L₀ = 512T. The work unit in the
table is a radian per T counts. The source uses nine
Fourier components per direction. The receiver acts
only inside a box of side L₀/4. The launch has tails.
The table reports the excess on four orthogonal box
modes above an independently counted blank, with the
sign reversed for a withdrawal.

| Pairs | L from work | R from work | From admissions | Excess in forward box after L₀ counts |
| ---: | ---: | ---: | ---: | ---: |
| 8 | .2945351 to .2945665 | .2945343 to .2945652 | .2945487 to .2945517 | .95983 to .95984 |
| 10 | .2945117 to .2945426 | .2945120 to .2945418 | .2945249 to .2945277 | .95985 to .95986 |

At release the same four modes in the launch box carry
more than .971 of the excess. In the opposite box after
flight they carry less than .00001. These comparisons
use the pointer of half width one. The two signs share
the admission data. Each work estimate uses its own
bank. The [reader](reader.py) sees no spectral data.
The common price per stock is absent from both price
tests.

The independent price intervals overlap on both signs
at each depth. Intersecting them and dividing by T gives
.0011505809 to .0011505925 and .0002876220 to .0002876247
radians per continuing count. The oriented cut resolves
−3 at L and +3 at R in thirds of the charge unit. The
two sign banks at both depths pass all 72 held aperture
comparisons. The transfer sign and cost of a failed
attempt both matter to the [balance](WORK.md).

## What could have gone wrong?

* Reducing the charged speed to three quarters while
  keeping the neutral path fixed leaves no price in
  the declared interval for either reader.
* Reversing the longitudinal spin term preserves the
  prices and the total capture. Four of the eighteen
  aperture questions per bank distinguish it.
* Reducing the internal coupling to three quarters
  moves the measured price at depth eight to about
  .22091. All three readers follow the changed price.
* A pointer of half width 1/1024 gives about .143 in
  each receiving box. It resolves the work but the
  coherent flight forecast loses its precision.
* The joint arrival at one shared receiver excludes
  the independent product model. The law supplies
  graded occupations. The rotation test uses the
  guide's spatial hop matrices and coherent control
  of their order.

## What kind of mass is this?

This is a work and motion measurement on an extension
of the [colour-speed guide](../TRAVEL.md). Its finite
apertures give positions on the supplied array.
The material interpretation requires independent
ranging, matching of events, a clock scale and a
source that realizes these controls. The construction
uses a filled reference, global packet preparation,
a matched electric exterior and a specified work
instrument. It has no derivation from the [registered
v4 schedule](../../../../SPEC.md). Its spatial half-turns
are symmetries of this array. Their interpretation
as laboratory spin requires a transfer to physical
rotations on the same records.

The [absolute exclusion](../../SCALE.md) on the original
rest links and the [three-line exclusion](../../FAMILY.md)
both apply. The test identifies neither a physical
electron nor a calibration to physical electron mass.

## Replay

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.packet
python -B -m "$p" --raw
python -B -m "$p" --source ideal --raw
python -B -m "$p" --source sharp --raw
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p"
~~~

The [replay](__main__.py) emits aggregate counts from
the finite probabilities. The prescribed drive uses
seed 4077605821. Both pointer widths use seed 4077605822
for a paired comparison. The additional work, segment
and rotation checks use seed 4077605823. These are
synthetic trials under the [count assumptions](PRICE.md).
The [full-generator checks](test_bank.py) and [count
controls](test_records.py) use the same domain.
