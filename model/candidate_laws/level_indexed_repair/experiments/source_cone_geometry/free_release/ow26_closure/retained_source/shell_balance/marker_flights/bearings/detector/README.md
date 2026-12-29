# Two landmark detectors measure the incoming ports of one paid flight

Before releasing the test pulse, each of B's three neighbours sends a marked calibration pulse on its own copy. C's three neighbours do the same. Each neighbour receives four grants. **The first incoming door in the detector's own book identifies the correct enrolled emitter in all six tests** on each of B3, C3 and the blank. Both ends sign the direct payment. Station 2 is a shared neighbour and serves as the reference centre for this survey.

Now give one grant to observer 20 on the settled B3 source. Follow its single mobile unit through every issue and receipt. The two detectors use their pilot results to decode where it came from. B receives the mark from 30. C receives it from 2, now accompanied by a mark picked up at B. The route is identical on unmarked copies. The initial work prices at B and C are (1, 2). The prices persist until the final receipt itself fills C.

| B3 launch | Receipt at B from 30 | Two subsequent receipts at 2 | Final receipt at C from 2 |
|---|---:|---:|---:|
| 20, no guide | 7 | 8 and 42 | 43 |
| 20, one earlier grant at 115 | 7 | 8 and 42 | 43 |
| 20, one earlier grant at 23 | 5 | 6 and 40 | 41 |
| 29, on all three mountings | 8 | 9 and 39 | 40 |

These numbers count contacts along an identified flight. They give no elapsed duration. On C3 and the blank, the same launch at 20 misses both detectors. A launch at 29 reaches B from 30 and ends there. The native receipts establish a direction **relative to the enrolled ports** and the held launch reproduces the B3 result.

### An angular reading on a specified ruler

Use the [reference screen chart](../../../../../../../../../screen.py) as a supplied angular ruler. Its root icosahedron has unit circumradius. Recursively normalize each new edge midpoint and each final triangle centre. Register each incoming side to the oriented great-circle tangent from the corresponding pilot's centre. Use the outward direction from 2 as the local radial reference. This convention can be calculated independently of all the source, guide and propagation records. It assumes the centres represent the lines of incidence.

| Receiver | Pilot's home | Registered angle to outward radial |
|---|---|---:|
| B | 2 | 0° |
| B | 12 or 30, distinguishable doors | 114.64537° |
| C | 2 | 0° |
| C | …788038 | 119.35463° |
| C | …788060 | 126.00000° |

This same construction gives a C/B centre-distance ratio of **1.17557050** and a ratio of **1.38196601** for the areas of the two geodesic disks centred at 2 on the screen. Calculations at 110 and 160 decimal places agree at the quoted precision. These are values on the supplied two-dimensional surface. The observers have yet to establish a conversion to areas of enclosing two-spheres in an effective bulk.

On this ruler the measured incidence at B has transverse sine 0.9089062. At C the pulse comes directly from 2 and the sine is zero. No positive finite lapse at B and C can conserve one nonzero optical impact parameter between these two readings. As a resolution test, suppose the screen distance ratio also gives the areal-radius ratio and each registered angle can err by at most the same amount. Equal lapse would require at least **29.714°** of angular tolerance. Holding B's angle fixed would require changing C's angle by **50.639°**. These thresholds test that choice of ruler. The detector directly resolves three port identities and has no measured angular width in a bulk frame.

There is a separate test that uses neither the angular ruler nor a clock calibration. The mobile unit leaves 2 for 7 and later re-enters 2 from 7 **before** delivery to C. Suppose 2 represents the same regular centre on both visits and the entire excursion is a single free null geodesic in a static ball with one centre, positive lapse and a regular increasing areal-radius branch. Any geodesic through the centre has zero angular momentum. Once it leaves, the outward radial derivative is positive everywhere on that branch; it cannot turn back there. Both centre receipts therefore exclude this interpretation of the entire paid sequence for every lapse profile in that class. Relays, reflection, or travel outside that domain change the test.

### A separate range measurement on the centre's own clock

On a new copy, give 2 four grants. A chosen landmark marks the first direct pulse from 2 as it arrives and admits three reply grants. Follow its direct marked return to 2. Each landmark receives its own trial. The following intervals count local receipts. In each three-grant reply trial the landmark registers zero intervening receipts before sending its return.

| Initial preparation | 2 sends to B → gets B's echo | 2 sends to C → gets C's echo |
|---|---|---|
| B3 | Receipt count 1 → 2 | 1 → 3 |
| C3 | 0 → 2 | 0 → 2 |
| Blank | 0 → 2 | 0 → 2 |

Emissions are dated to the last known receipt count. With uniform period *T* at 2 and strict local succession, B3's total echo durations lie in (0, *T*) for B and (*T*, 2*T*) for C. Equal physical turnaround latency would rank C's travel time above B's. That latency is unresolved. B sends its echo immediately in local ledger order. C pays two other neighbours before issuing its echo. Reducing C's reply budget from three grants to two leaves 2's dates unchanged while C registers two extra receipts before its reply. With zero reply grants C sends no direct echo on the B3 exposure. The radar target's first incoming payment can fill a vacancy on these copies. This survey supplies a measured optical comparison alongside the chart; an independent areal-radius ratio for the retained source is still open.

Run `python3 -ISB read.py` for the [observer comparison](read.py) and the [independent surface computation](screen_reference.py). With the reference simulator environment, `python3 -IB acquire.py` regenerates the [pilot, science and radar records](books.json.gz) on Level 202 collars of widths 14 and 18.

[Two observers on a freely retraced circuit](reciprocity/README.md) compare their first two receipts against the source reversal and blank.
