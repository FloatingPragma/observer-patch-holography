# Three connected charge groups in the Level 202 camera

**Two overlapping choices of nine owners already give the neutral combination in the archive.** On fresh copies of either geometry, with six retained $+e/3$ readings held fixed, the two strict writes predict equal chances of zero and $+e$ for the nine. This supplies addresses for a test without moving the stocks. It leaves the three-group identity and binding test open.

[Reader](measure.py) · [All edges, placements, charges and controls](readings.json) · [Original camera](../../ARCHIVED_SOURCES.md) · [Exchange and work test](../README.md)

## What the owners recorded

Use the deposited radius-24 camera around storage row 48006004 of Level 202 radius 7,904. Rows in the table are storage indices within this run. The two strict links have distinct [catalogue](../../../../runs/level202-r7904/catalogue-census.json) entries. The camera supplies the surrounding singles.

| Public footprint | Endpoints and slots | Formation rank | Settled charges in thirds |
|---|---|---:|---|
| [79044659050731](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044659050731) | 47957863 at 1, 47957864 at 1 | 18 | −3, 0 |
| [79044659195276](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044659195276) | 48006045 at 0, 48006089 at 2 | 13 | −3, 0 |

Each is a single strict seam. Neither catalogue entry labels a nine-owner object. Put the probe at 47957864. Each column below lists a connected path with its strict endpoint first in the list. All nine owners together are connected without the probe.

| Choice | First triple | Second triple | Third triple |
|---|---|---|---|
| I | 47957863, 47957858, 47957860 | 48006045, 47957857, 47957905 | 48006089, 48006065, 48006092 |
| II | 47957863, 47957858, 48006047 | 48006045, 47957857, 47957860 | 48006089, 48006065, 48006092 |

The owners sum their settled charges before the booked comparison. Both choices give $(-1,-1,+2)$ in thirds and a neutral probe. These choices share eight owners and both strict links. They give one recorded pair of weak outcomes. Only the probe reaches the edge of the camera. Its two omitted neighbours, 47957862 and 47957861, are present in the reporting core and each reads $+e/3$. Thus an empty exterior cannot be assumed. These sums use the stock charge reference. The recorded primary seam currents measure changes.

The 901 owners include 398 retained thirds and 71 strict endpoints, with 35 complete strict pairs. Enumerating enrolled paths with two retained thirds and one strict endpoint gives 48. Among their 17,296 unordered triples, 956 overlap, 15,759 more fail the two-pair condition, and 579 more have disconnected nines. The two survivors exhaust this camera and this rule. Selection used the required inventory and connectivity. It used neither the weak outcomes nor work. The rule was chosen for the quark question and the camera was chosen earlier around a third-charge donor. These counts give no population rate.

## What a repeat would test

Keep the six colour-charge readings and both double/vacancy inputs. No colour projection, orientation selection or loading is required for the charge prediction. Each [strict write](../../../../electric.py) has four orthogonal stock and collar records with squared amplitude $1/4$. Summing all 16 products gives the four ordered triples below with probability $1/4$ each. One strict link stays within the nine and contributes $-e$ in total. The other shares its $-e$ between the first triple and the probe.

| Probe | Possible triples in thirds | Nine-owner total | Probability given six retained thirds |
|---|---|---:|---:|
| 0 | (−1, −1, +2) or (−1, +2, −1) | 0 | 1/2 |
| $-e$ | (+2, −1, +2) or (+2, +2, −1) | $+e$ | 1/2 |

The archive contains only the first listed outcome. At each probe value there are just two charge words related by one exchange. With all weak positions fixed, the other seven contacts have a missing partner. Even ideal visibility gives a score at most $2\sqrt{(1/2)(1/2)}=1$ before any further preparation. Both reconstructed sharp colour lists lack label 2 and have zero overlap with the [three-pair determinant](../../ARCHIVED_SOURCES.md#supplying-the-six-colours-of-the-charge-tagged-chamber). The colour labels are reconstructed from the seed. A collective colour response was never measured on those stocks.

A separate control adds the booked forward currents at the same owners. Row 47957863 exchanges with the probe and 48006045 exchanges with 48006048. Both fixed triples gain $+e$. The predicted fixed-site sums become $(+2,+2,+2)$ in thirds before the inverse restores the readings. This control uses full exchanges on a separate copy and establishes no free decay. Neither the Level 1 work bound nor the compensated detector signal transfers to these addresses.

## Reproduction

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From RER run the first command on the deposited camera. The second checks all its rows against bounded native windows, both ranks and flux signs on each complete strict pair, the omitted probe neighbours and the two public footprints in authenticated shard 219. Set `ARCHIVE` to the release observations directory containing `audits`.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.contrast_floor.camera.measure
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.contrast_floor.camera.measure --archive "$ARCHIVE"
```
