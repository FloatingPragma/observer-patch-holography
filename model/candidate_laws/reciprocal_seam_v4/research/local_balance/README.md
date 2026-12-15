# Can an observer at one address weigh a charge?

**A local release and comparison with a store put the lowest
price between .3926906 and .3927075 radians per count.** Four
independent simulations give overlapping intervals. A directed
transfer gives the same price from its acceptance fraction and
current. Neither inversion uses a known charged frequency.

This is the [four-seat comparison law](../turning_scale/README.md)
with a different instrument. The addresses form a periodic
array with four sites on each of three axes. The observer at
address zero operates a source and a stationary store there.
Other receivers are needed for the spatial test. They match
release and port labels, phase settings and numbers of continuing
records after their own release, including waits. The comparison
uses a supplied common calibration. No laboratory mass fixes it.

[Decisions](PLAN.md) · [Local inference](CLOCK.md) ·
[Hidden lines](WINDOWS.md) · [Frozen arrival comparison](FORECAST.md) ·
[Current and work](CURRENT.md) · [Two local stores](CONTACT.md) ·
[Inertia after launch](INERTIA.md)

## Can another holder collect the charge?

**L records a launch at (0,0,0) and R recovers it at (1,2,3)
on over 99.994% of attempts.** Their [local contacts](CONTACT.md)
use the lower neutral tag spacing. Both remain connected
for 8,192 counts each, with a separate free interval between
them. The conditional launch price lies between .39260 and
.39278. Both switch costs are resolved. A perpendicular
receiver and a blank each give fewer than six hits per
million attempts. Copying the input line halves recovery
of a coherent combination.

The [positive window test](WINDOWS.md) permits arbitrarily
many lines. It puts more than .01417 weight within .001
of .39270 and less than .000061 between zero and .35.
A faint lower excitation remains possible.

## Does the launch price agree with inertia?

[A push after the same launch](INERTIA.md) gives inverse
curvature between 2.544 and 2.549. Multiplying by the
squared speed of a separate neutral signal gives .39233
to .39307 in price units. Reducing the spatial term of
the charged comparison by a quarter preserves the rest
price and changes this answer to .69688 through .69937.
The kinetic test uses a supplied phase gradient as momentum.

## What is localized by a short contact?

The observer offers one extra lower or removes one lower at
address zero. On accepted additions or vacancies about 92.62%
of the absolute excess is there at release. The other occupied
ports constrain the emitted packet. At count seven only
.0117% remains at that address. The local receiver can weigh
the lowest contributing line because the interfering records
also carry its phase.

The mean excess work of an accepted packet is about 1.3144
with energy standard deviation .4269. The lowest line is a
uniform mode. The packet and this line answer different
questions. A persistent localized rest object would require
other evidence.

| Local booking | Lowest line | From directed current |
| --- | ---: | ---: |
| Addition on line 1 | .3926907 to .3927075 | .392658 to .392746 |
| Addition on line 2 | .3926906 to .3927075 | .392655 to .392744 |
| Vacancy on line 1 | .3926906 to .3927075 | .392654 to .392743 |
| Vacancy on line 2 | .3926907 to .3927075 | .392655 to .392744 |

The local interval and a neutral measurement predict all
1,024 held-out address differences. A changed route with
the same spatial symmetries gives the same ideal local
record at every count. It misses 352 address differences.
The price does not determine the routing.

## What makes the work test different?

A phase impulse on the entire guide excites both frequency
branches. Two preparations with the same clock reading give
currents of −.11817 and +.32528 at one count. Exchanging a
single rest port with the moving port instead gives +.22672
on both accepted channels at counts zero, one, three and
seven. About 21.13% of attempts fail and heat the guide.

A [separate six-site supply](CURRENT.md#who-pays-for-the-refusals)
covers the work on both outcomes. It uses an ideal coherent
average of contacts and a path selected after the prices
were known. The calculation checks their consequences. It
provides no implementation of these controls by scheduled v4
and no independent calibration from a measured particle.

## Scope and replay

These comparisons use a prepared finite array. They leave
open whether the registered law selects such a localized
charge, whether it has the electron's laboratory identity
and how to calibrate a physical rest mass independently.
They use no 511 keV anchor and request no OpenWave credit.
The [preparation, spatial turn test and battery](../turning_scale/README.md)
retain their stated domain.

From the repository root run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.local_balance
python -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/local_balance
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/local_balance/Balance.lean
```

Append `--raw` to the first command for all marginal counts.
The [tests](test_local.py) include an independent propagation
on all active occupation words, a wrong-support input and
alternative controllers. All frequencies are on the local
continuing-record scale.
