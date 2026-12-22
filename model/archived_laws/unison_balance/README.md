# What can two observers weigh from recoil?

Unison Balance is a candidate with a single charge for
motion, the electric source and consent. The final law
remains open. Two readers can recover the same invariant of
a moving pair and predict later readings. Its possible values
follow from the opening directions. The phase measured against
a transported reference stays fixed. These records give
neither independent proper time nor an electron mass.

The [law and proof](LAW.md) give the changed comparison,
the price in lost fairness and the scope of the clock
exclusion. The [error calculation](ERRORS.md) gives the
reader resolution, the conditional predictions and the
likelihood test.

## 1 · Substrate

Each home starts with zero, one or two shares from the
ordinary seven label preparation. Each share also has a
wave of unit intensity on a randomly chosen port ray.
The same offer that decides which home gets a second
share responds to the waves it carries. The fair control
switches off this response. Its original contact words,
readings and hand signs agree with the parent law.

The pilot used Level 1 bookings 6092 and 7092. The test
used four fresh Level 2 bookings. Both settings settled
on every booking with both the Spindle and Loom hands.
The hands gave identical results for the readings below.
Count each booking once. The [replay](release.py) checks
two legal orders, the Collider and Python allocation
services, and two forms of the wave calculation at 96
and 160 decimal digits. The field and meters use binary64.
No precision test rules out every rounding error.

## 2a · Observer measurements and effective quantum fields

Observers 0 and 319 each receive the records of all 320 homes
at Level 2. They have the same active records after delivery.
An encounter of two doubles ends both tracks. It leaves two
new starts whose relation to the incoming pair is unknown.
Of 509 segments, 326 ended this way, 172 ended in a split
and 11 reached consent. A contact orders the next comparison.
Its duration is unknown.

The pulse reader resolved 189 segments from the first four
to eight exchanges. The port reader resolved 226 from up to
sixteen encounters including holds. Their error regions
overlapped in all 179 common cases. They share calibration
and single wave readings. The pulse prediction of both
exiting waves together passed on 58 splits, the port
prediction on 57. The port reader also predicted 5,899
later aperture readings within the stated errors.

After the inversions, the four possible opening values
accounted for every resolved interval. In order of increasing
value the pulse counts were 0, 89, 70 and 30.
The port counts were 0, 102, 88 and 36.
Unresolved segments give no evidence for absence of a species.

### One exchange at observer 319

The [worked example](example.py) finds the first split
in each booking with both readings and a later exchange.
In booking 34193 the pair at home 98 had 31 opportunities.
The pulse interval for the quadratic invariant was
[2.88392, 2.90492]. The port interval was [2.83526, 2.95382].
At the crossing from 99 to 97 the entering intensity was
0.921455. Given the outgoing direction rounded to
(−0.292, −0.814, 0.502), the predicted intensity was
0.975045 within 0.005421. The withheld counter gave
0.975197. At the final split the predicted sum was
2.945916 and the two counters gave 2.945918 together.

This additional [scattering check](recoil.py) uses a direction
from the same outgoing pulse. All 2,618 exchanges after
resolution had a bounded prediction containing the reading.
Of 1,972 predictions with radius at most 0.02, 1,931
excluded equality with the entering power at meter resolution.
The fair control also obeys this scattering rule. A separate
test asks whether the pair actually affects its motion.

### Does the next movement depend on the pair?

The pulse forecast uses earlier impulses and the current
link calibration. It withholds the current port ratio, both
offers, the movement and the outgoing wave. The table gives
natural log likelihood gains over fair allocation, separately
for the signed offer difference and the movement sign.
The last two columns repeat the predictions on the fair
control. Each column has its own qualifying histories.

| Booking | Decisions on Balance | Offers | Moves | Fair offers | Fair moves |
| --- | ---: | ---: | ---: | ---: | ---: |
| 34193 | 1,058 | 29.01 | 25.79 | −73.97 | −53.82 |
| 35193 | 1,634 | 58.07 | 31.22 | −74.88 | −41.25 |
| 36193 | 1,219 | 43.90 | 27.27 | −42.79 | −31.12 |
| 37193 | 1,420 | 63.84 | 34.03 | −51.00 | −31.45 |
| Total | 5,331 | 194.81 | 118.32 | −242.64 | −157.63 |

The test required a likelihood ratio above 100 on each
reading across the four bookings. Both passed. They use
the same offers and cannot be multiplied. There were 8,387
eligible encounters in all. Before resolution the predictor
gives the fair answer. Of the 5,331 later decisions, 2,618
moved the pair. Omitting the latest recoil on the 4,989
comparable forecasts cost 123.21 and 71.46 log units.
Using the near polarizer alone cost 227.12 and 160.98,
forcing full contrast cost 82.36 and 56.88, and reversing
the direction cost 728.99 and 452.02.

The pilot at observers 0 and 79 had only 106 resolved
decisions. Gains over fair were 0.85 and 0.76. Omitting
the latest recoil did slightly better there. The experiment
tests whether delivered pulses recover a coupling supplied
in the law. It does not derive that coupling.

## 2b · Emergent consensus universe

Across 211,200 home visits the electric score was 59,911.19.
The moving source predicted 60,908 with variance 554,268.
A stationary source predicted zero. The two observers agree
on one charge history. They share the original meters.

The transported phase stayed fixed across all 3,614
resolved crossings and 3,758 holds. Another 711 comparisons
had insufficient signal. A reference fixed in each holder's
own basis changed on every resolved crossing. The link
turn alone explains this change. A surface carrying internal
polarizations remains compatible with every reading. These
tests establish no spatial third direction, free particle
identity, clock rate or gravity.

## Replay

From the repository root use a clean
[Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
and a new output directory. The Collider executes the
load service. The [Python driver](law.py) supplies the
conditioned offers, waves, mesh, hands and memory.

```sh
python -m model.candidate_laws.unison_balance.release OUTPUT COLLIDER
python -m model.candidate_laws.unison_balance.audit OUTPUT/pilot OUTPUT/live
python -m model.candidate_laws.unison_balance.example OUTPUT/live
python -m pytest -q model/candidate_laws/unison_balance
```

Manifest SHA-256 on Python 3.13 and NumPy 2.3.5, with
one BLAS thread. The digests identify the local releases.
The [audit](audit.py) checks both deliveries and the files
of each release. Different numerical builds can change
the bytes.

| Level | Hand | Manifest SHA-256 |
| --- | --- | --- |
| 1 | Spindle | `8020d1fb5729f30048acca79a901e38d4ae1b624ca0bffade3c3024de956481a` |
| 1 | Loom | `27c768b6e8ec505441958787b7c54f527b925451beecd1ce85a86036b5be0dc3` |
| 2 | Spindle | `f69f0037799d359d629fe846894dede1272b7992043268a9c1986730a68a5ab5` |
| 2 | Loom | `1c31c2f28164e184f0c063b845b231778d396b8220892d6aaf7c6b12e448ffc6` |
