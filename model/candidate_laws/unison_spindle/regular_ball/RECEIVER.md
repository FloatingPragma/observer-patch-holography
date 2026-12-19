# A fresh comparison at homes 0 and 319

**The planned single-history test is inconclusive.** On Spindle
L2-788093, receiver 0 gets 1.777 and 1.876 standard errors of
excess cost against the two work prices. The threshold is
2.576 for both. Receiver 319 can repeat the same comparison.
It is one shared measurement. No replacement history enters.

[Plan](PROSPECTIVE.md) · [Generator](prospective.py) ·
[32 bookings](receiver/manifest.json) ·
[Frozen choice](receiver/selection.json) ·
[Complete selected journal](receiver/records/L2-788093) ·
[Reading and seals](receiver/reading.json) · [Replay](REPLAY.md)

## 1 · Law and provenance

The standalone Collider at
[5e1371f82](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
ran the 32 random L2 Spindle histories to their own stops.
All 2,455 active writes belong to these complete settlements.
The second execution reproduced every `home.json`, `pass.npz`
and `versions.npz` byte for byte, with matching deliveries at
homes 0 and 319. The manifest SHA-256 is
`a815c668be5ff4c8056e68fdbf9d22384717153ebca47e9e32edbd4c60fd2c0f`.

The experimenter selected one history by predicted sensitivity
before scoring any held-out meter. Only the initial preparation,
layout, recorded opening differences, transactions and window
length enter. Under the ideal independent Gaussian law these
settings are independent of the meter errors used in the test.
The [design](PROSPECTIVE.md) is recorded at `f89b1fc68` and
the [selection](receiver/selection.json) at `e4be64876`.
The experimental selection does not estimate the fraction of
unconditioned histories with a shortfall.

## 2a · One receiver's comparison

On L2-788093, 55 active writes are followed by delivery.
Home 0 last receives at local version 78 and seals at 79.
Home 319 last receives at 76 and seals at 77. All 320 inboxes
pass the arrival check. Their common active SHA-256 is
`e8c5cf78a281b5ac539dad640f8097556a3bf7af868e4c126867e4f921157325`.
Use one origin write with the Spindle modular increment
$\pi/(6\log 3)$ on the supplied reference. Comparing matching
labels assumes the aligned preparation. Delivery time is separate.

The [electric test](FLOOR.md) gives positive weights only to
closings 23 and 24, approximately 0.296 and 0.704. Its estimate
also uses the increments and paired meters across the 24 cuts.
The linear lower estimate of electric cost is 225.18 in the
central action units. Both work prices include the entire
opening potential.

| Quantity | Source first | Midpoint |
|---|---:|---:|
| Predicted score used in selection | 2.414 | 2.526 |
| Measured allowance | 153.61 | 150.73 |
| Estimated excess | 71.57 | 74.45 |
| Measured score | 1.777 | 1.876 |
| Simultaneous lower limit | −32.18 | −27.75 |

The [independent reader](receiver.py) uses the other endpoint,
a second angular basis and a minimum-norm solution on whitened
meter rows. The differences in excess and variance are below
$6\times10^{-11}$. The negative limits permit zero excess.
The forecast selected for its sensitivity cannot discharge
this empirical test by itself.

## 2b · Clock and gravity

The [flight calculation](TRANSIT.md) on these same transactions
requires at least 0.77002 wall radii per write for the recorded
hand trips, or 1.04252 if every appointment sends a signal.
These imply at least the tested windings even allowing a mass,
on the specified flat calibration with constant station epochs.

A [separate optical calculation](OPTICS.md) uses the same
sphere's electric powers. A comparison with prices and a
constraint on the gravity of a specified scalar answer different
questions. The latter needs an independent assignment of
stress, boundary data and the gravitational equation.
