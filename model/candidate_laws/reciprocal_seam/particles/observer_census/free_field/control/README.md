# Can the receivers detect a freely oscillating pair?

The Level 3 control uses the archive wiring of all 1,280 owners. Observer 0 identifies the enrolled component. The [registered enrollment](readings.json) gives 395 faces and **no two-face oscillation in 77,815 supports**. A deliberately changed enrollment supplies a positive control. It checks the instrument and the [declared c2 and c3 construction](../../../../SPEC.md#declared-construction). It adds no species or observed occurrence to Level 202.

## Reproduce

Run here with Node 22 or newer, a little-endian machine, a C++17 compiler and [Large Defect Collider at 1c72499](https://github.com/muellerberndt/large-defect-collider/tree/1c724992895ff8009c1926ba991090cf89e76334) beside the RER checkout.

```sh
node control.mjs --online
node audit.mjs --online
```

Both commands check [the archive manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level3/manifest.json) for release `20261203-electric-seams-v1`, SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`, then the material hashes, Collider module hashes and saved receipts. Omit `--online` to use My Passport, or use `--archive DIR` for a release's observations directory. Use `--collider DIR` for another Collider checkout. With `--write` the commands regenerate receipts. The audit includes the control and compiles the two C++ readers under a temporary directory.

## What observers can compare

Collider regenerates every peer, reverse slot and enrollment flag from the Level 3 seed. For the positive control, enroll all gateways except full-chart seam numbers 1, 6, 16, 21, 28, 411 and 423 in both directions. Native hexagons 3 and 4 become faces 2 and 3 in Collider's zero-based chart. Five sides of each lead to the same surrounding face of area eight.

Use the electric difference `E₀ = C u` with `u = e₂ − e₃` and zero magnetic difference. Stop driving after preparation. Each owner compares its outgoing reading with the opposite sign at its peer, matching record counts from the opening reading under c3. The two face circulations, assembled from these oriented readings, give the projection `r = (circ₂ − circ₃)/14`. The common exterior cancels, giving `Cᵀ C u = 7 A u`. Thus with step 1/3 the exact prediction is `r₀ = 1`, `r₁ = 2/9`, `rₙ₊₂ = (11/9)rₙ₊₁ − rₙ`.

| Matched count | 1 → 12 | 1 → 3 | 1 → 3 with exterior disturbance | Projection in both runs |
| --- | ---: | ---: | ---: | ---: |
| 0 | 2 | −1 | −1 | 1 |
| 1 | 4/9 | −2/9 | −5/9 | 2/9 |
| 2 | −118/81 | 59/81 | 32/81 | −59/81 |

[The receipt](readings.json) names both ports at each receiver. Through count eight the pure launch passes all 34,434 directed readings, the blank stays silent and exact inversion returns the opening field. Adding opening magnetic differences +1 on face 1 and −8 on face 4 preserves total flux and changes the side reading while preserving the projection. Launching just the first face changes the previously quiet receiver 0 → 256 to −5/72 on the first comparison. Restoring all seven gateways and launching the original two hexagons changes 0 → 3 from zero to 1/9. These are calibrated field comparisons under a continuing record program. The archive supplies wiring and primary records, with the later readings computed by Collider.

## Independent check of the Level 202 readers

[The audit](audit.json) feeds eight small fixtures to [mesh](../mesh.cpp) and [measure](../measure.cpp). For the registered sphere it reads the archived electric thirds. There are 516 first changes among 1,595 interior nonbridge comparisons, 486 from a zero opening. Changed fixtures use synthetic enrollment and a one-face launch in thirds.

The control tries **every** pair on each complete Collider chart. A positive-frequency mode must have zero area-weighted sum because the rows of C sum to zero. For each pair a,b it therefore computes `Cᵀ C u` directly for `u = K_b e_a − K_a e_b`, with K the corner counts. It requires a positive entry at a, its opposite at b and zero elsewhere. This bypasses both the candidate search and the checksum. The C++ search can visit each adjacent pair directly. A nonadjacent pair must share every neighbor, including the chosen neighbor with smallest degree. Equal weighted multiplicities give equal modular sums, and every survivor undergoes exact comparison.

The fully enrolled sphere returns zero pairs. The edited fixtures each give one pair, including a nonadjacent pair with λ = 6 and an unequal-area pair with two shared seams and λ = 7. The latter checks the weighting. The receipt uses Collider numbering for complete pairs and the C++ reader's numbering for admitted pairs, where zero marks uncertified data.

Three cropped fixtures check every certified face against its full counterpart, including every dart, corner count, circulation, listener tree and first change. Independent distance relaxation on the complete chart counts steps to an uncertified face. Each field step can pass a magnetic difference at most one face farther. Opening a unit difference on all uncertified faces leaves every promised reading unchanged. One comparison later, 232 of 241, 269 of 334 and 17 of 19 listeners respectively distinguish the perturbation. The adjacent pair survives at radius 15 and is correctly withheld at radius 6. This tests the conservative guarantee. Other exterior preparations can remain indistinguishable.
