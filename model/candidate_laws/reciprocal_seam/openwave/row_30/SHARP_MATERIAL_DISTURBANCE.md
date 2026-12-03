# An ordinary material disturbance reaches a fourth observer

Level 202 owner 1597171854 began with one load. On a replica, remove that load and keep every other preparation, enrollment and service order fixed. Four ordinary contacts then carry the one-load difference to owner 1597172612. At rank 25 this owner and its neighbour 1597172615 can distinguish the two preparations. They read a vacancy at the receiving owner in the changed arm and a single in the original arm. The original paired readings are archived. The vacancy arm is an exact application of the primary rule to that controlled preparation. [Original material experiment](../../thermal_probes/material/README.md) · [Native byte projection and both arms](sharp-material-disturbance.json)

| Shared service rank | Comparing owners | Original loads after service | Vacancy arm after service | Original outward electric flux, thirds of e |
| ---: | --- | --- | --- | ---: |
| 4 | 1597171854, 1597171842 | 1, 1 | 0, 1 | 0 |
| 8 | 1597171854, 1597171849 | 1, 2 | 1, 1 | 0 |
| 16 | 1597171849, 1597171851 | 1, 1 | 1, 0 | +3 |
| 21 | 1597171851, 1597171848 | 1, 2 | 1, 1 | 0 |
| 22 | 1597171848, 1597172612 | 1, 1 | 1, 0 | +3 |
| 25 | 1597172612, 1597172615 | 1, 1 | 0, 1 | 0 |

At ranks 8 and 21 the vacancy arm brings a vacancy and a double together. The strict repair produces two singles. At ranks 16 and 22 the original arm makes that repair. Alternating the arm that writes the strict receipt moves the difference to the next observer. The receiver therefore detects a change in material occupation without booking a transfer. The readings resolve neither the trajectory of an individual neutral daughter nor a complex matter phase. They supply a positive control for receiving apparatus used in the Row 30 wave experiment. [Exact condition for preserving or moving a sharp difference](MaterialRoutes.lean)

## Reproduction

The projection contains the native material and electric bytes, neighbouring key offsets and reciprocal slots for 12 reporting owners in release `20261203-electric-seams-v1`. The verifier follows every enrolled service incident on the current holder, including quiet comparisons. It checks both owners’ words, multiplicities, service ranks and electric signs before deriving the path. The radius-7904 archive reproduces the same material and electric words at these native addresses. The two archives share their seed and spatial overlap. [Radius-3000 archive manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) · [Radius-7904 archive manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/manifest.json) · [Independent reader](sharp_material_disturbance.py)

From the RER checkout, the first command replays the bundled bytes. The second reads the raw local archive directly and checks its projection against the receipt. Use the run folder containing `manifest.json` and `material/`; `--material PATH` can point to a separately downloaded material directory for that same run.

```sh
reader=model/candidate_laws/reciprocal_seam/openwave/row_30/sharp_material_disturbance.py
python3 -B "$reader"
python3 -B "$reader" --run "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904"
```
