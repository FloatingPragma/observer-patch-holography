# How many directions can the two electrodes distinguish?

With silent preparation and [all charges restored](pilot/README.md) the two components reduce to one for these inside launches. [Two other rims](../../beam/README.md) give two independent signals while restoring all charges.

The [one-clock flight test](../../local/FLIGHT.md) needs calibrated launch angles. For the two equal-clock controls a tagged reply at 30° would distinguish the alternatives.

**Two independent electric responses reach the outside in one comparison.** The original relay sees only one linear combination. Adding a reading at a second outer contact separates the two contributions. Even this pair cannot determine the [physical launch and arrival angles](../../local/README.md).

[Reader](read.py) · [Results and addresses](record.json) · [Independent checks](test_direction.py) · [Original echo](../README.md)

## Use the same charged copy

Use [77348–77458, shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0), release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Use the same three charging exchanges and exterior primer as the echo. The [extra row](../../tick/read.py) verifies the second listener's partner. These are simulated follow-ups using archived addresses and opening labels. The choice of contacts followed inspection of the chart. The mixed comparison is an algebraic check.

On separate copies exchange on tap 6, tap 7, both or neither, with the field parked. The two launches have disjoint endpoints inside the electrode. They preserve its total charge. Compare each listener's first free reading to its idle copy, with appointments matched as in the echo. Use the signed difference in the stored tap direction. The receipt lists full addresses. Here the common owner prefix is 136024.

| Tap | From → to | Role |
|---:|---|---|
| 6 | 1572 → 1575 | Original launch, −4 thirds |
| 7 | 1573 → 1594 | Second launch, −3 thirds |
| 21 | 1240 → 1572 | Charged contact at the relay |
| 23 | 1243 → 1240 | Relay, reversed relative to its trigger |
| 37 | 1547 → 1544 | Second listener at the outer electrode |

## The smallest extra comparison on this aperture

At sender 1572 the other internal tap 9 exchanges two stocks with the same charge. It writes zero. At relay 1240 the only two enrolled taps 21 and 23 have the same ordered incident faces 77339 and 77352. No launch confined to interior contacts writes either tap directly. Hence their first differences coincide for **every** such launch. They carry one independent linear response.

All 13 internal contacts touch only four faces. Faces 77348 and 77458 have every rim contact inside. At most two face changes can reach exterior contacts in one free comparison. Write the area of each face as its corner count divided by six. For different taps the transfer coefficient is −1/9 times the sum of the oriented incidence products divided by the shared face areas. Face 77352 has area 1 and face 77339 area 19. Tap 37 sees just the second of these. The [chart](../../../../../../particles/observer_census/free_field/rest_term/extract.py) omits same-face bridges from incidence. They count in area.

| Launch | Tap 23 change | Tap 37 change | Relay reading | Reply |
|---|---:|---:|---:|---:|
| Idle | 0 | 0 | 20/57 | No |
| 6 | 4/9 | 0 | −16/171 | Yes |
| 7 | −1/57 | −1/57 | 7/19 | No |
| 6 and 7 | 73/171 | −1/57 | −13/171 | Yes |

The two single-launch columns have determinant −4/513. One extra outer contact therefore attains the two-component bound. Tap 37 isolates the second contribution. Subtract it from tap 23 to recover the first. The calibrated amplitudes at 23 alone also distinguish this finite four-symbol alphabet. Rank counts independent linear components, even when the source strengths are unknown.

A strict absolute error below 1/114 on each reported **difference** separates these four rows. With error ε the determinant can change by at most (4/9 + 2/57)ε + 2ε², less than 4/513 at that limit. The original sharp decision threshold 22/171 survives absolute relay errors below 35/171 on these trials, but gives the same answer for either value of the second bit. These are resolution requirements on exact means. No finite trial precision is claimed.

## An invisible change even with perfect resolution

Exchange also on tap 4, from 1574 to 1241. Its +4 write cancels tap 6 on face 77352 and leaves equal opposite circulations on 77348 and 77458. Each of the latter touches 77339 five times and 77352 once. Their areas agree. In the free update the opposite magnetic changes therefore induce opposite electric increments along the two internal rims. Their contributions at both shared faces cancel again. Induction gives zero exterior electric difference for every free count on the fixed chart, with zero initial magnetic difference and no subsequent bookings. The two interior taps change by +32/9 and −32/9 at the first reading. Adding the pair to launch 7 also leaves its exterior history intact.

Thus a direction in this response space is a comparison of electric marks. The [celestial theorem](../../../../../../../../../Lean/Geometry/CelestialSoldering.lean) needs a future-null displacement and an identification with an observed bearing. The two contact changes supply neither the radial normals nor a calibration to directions of a single ray. The 1.04° and 9.09° forecasts remain distinct predictions for a separate experiment.

From the research root, omit `--full` for offline replay.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo.direction.read --verify --full
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/echo/direction
~~~
