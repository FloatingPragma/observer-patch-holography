# Can observers reconstruct the route from the electric field?

**Three local comparisons recover the three transfers. A fourth checks their joint prediction.** On [footprint 79044661257994](https://ldc.floatingpragma.ai/catalogue.html#species/charged-leptons), eight observers who took no part in formation or transport can make this comparison. The same results fit one negative single, two singles and one double. The receiver needs a local comparison to distinguish them.

[Four-pair receipt](listeners.json) · [Authenticated geometry](listeners.py) · [Native operations and field replay](listeners.mjs) · [Independent calculation](test_listeners.py) · [Finite implications](Listeners.lean) · [Eleven separate archive checks](CROSSCHECK.md)

## One measured neighbourhood and six preparations

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The script checks the mounted manifest, the pinned Collider directory and block 1486 of seven native arrays. The [source, partner and two receivers](README.md#what-observers-can-agree-on) are A, H, B and C. The archive gives the encounter at A–H and the sharp A–B out-and-back comparison. The second booking, alternative openings, spare blanks, matched incident fields and field wait are supplied on replicas. No additional propagation between writes is assumed. These are calculated first readings on that geometry. The listener selection used the known geometry and the fourth reading is a consistency check.

Call the outward changes at A toward H, A toward B and B toward C respectively x, y and z, in thirds of e. Compare each listening link with the same incoming field without the writes. The receiver uses one field update under [c2 and c3](../../../SPEC.md#declared-construction). For the two incident faces let t be the oriented sum of the rim changes and K the number of corners. From the two face updates at equal incoming magnetic reading, the oriented change is (2/3)(tᵣ/Kᵣ − tₗ/Kₗ). Both incident faces are complete, including joins across unenrolled gateways. There is no other strict service on any rim here. Each neighbour at the other end reports the opposite orientation.

| First observer (slot, port) | Peer (slot, port) | Left, right corners | First change |
|---|---|---|---|
| 1553752968 (0, 1) | 1553752644 (2, 2) | 6, 6 | a = x/9 |
| 1553752691 (0, 8) | 1553752689 (1, 10) | 6, 12 | b = (y−x)/9 |
| 1553752661 (0, 2) | 1553752669 (2, 1) | 12, 6 | c = z/18 |
| 1553752998 (1, 10) | 1553752999 (1, 8) | 6, 30 | d = −(y+z)/9 |

Three independent real transfers require at least three scalar linear readings. Here x = 9a, y = 9(a+b), z = 18c. Withhold the last pair and predict **d = −a−b−2c**. Reversing only its reported sign fails on the two-hop trial. For alternatives spaced three thirds apart, absolute errors below 1/12 in each of a, b and c suffice for nearest-choice recovery. A common bound ε on all four gives a consistency tolerance 5ε. The exact replay uses rational arithmetic.

| Opening and booked moves | a, b, c, d | Local tests at B, C on matched copies |
|---|---|---|
| Lower held at A | 0, 0, 0, 0 | 0, 0 |
| Upper at A, send twice | 1/3, −1/3, 0, 0 | 0, 0 |
| Lower to B | 0, 1/3, 0, −1/3 | +3, 0 |
| Lower through B to C | 0, 1/3, 1/6, −2/3 | 0, +3 |
| Extra lower at B, send B to C first and A to B second | 0, 1/3, 1/6, −2/3 | +3, +3 |
| Withhold the birth and send the double through B to C | 0, 1/3, 1/6, −2/3 | 0, strict |

The double and the lower each carry −3. In those two trials the initial charge and field can be identical, the birth writes zero or is withheld, and the bookings write the same changes in the same order. Every subsequent free field comparison then agrees by induction on the common update. A repair against a vacancy at C distinguishes the two. The extra-lower trial has a different opening and order. Only its changes following both moves are equated here. The script checks the turns in both orientations, the two collar outcomes of each sharp assignment and the four outcomes of a strict refusal.

## What this establishes for the mass test

The four observers can recover the [two electric costs](README.md#one-calibration-two-ways-to-double-it) once given the starting link fields. They can even predict another electric record. That prediction is unchanged under every allowed additive load energy. The local comparison answers how many negative singles arrived. It supplies no excess energy for each. An electron assignment would need a distinct physical measurement of the same charge.

Run from the RER root with the sibling Collider checkout and the mounted electric release.

~~~sh
study=model/candidate_laws/reciprocal_seam/openwave/row_02/catalogue_balance
python3 -B "$study/listeners.py" ../large-defect-collider --verify
python3 -B -m pytest -q "$study/test_listeners.py"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$study/Listeners.lean")
~~~
