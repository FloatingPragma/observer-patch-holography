# Unison Rise

## Rule and experiment

Each home advanced the same local reference according to `q″ = (3q⁵ − q)/4` and turned its hand at a rate proportional to `q²`. Homes 0 and 15 exchanged signs to test whether an expanding de Sitter geometry could predict later arrivals.

## What worked

After calibration on the first round trip, the root mean square error for six later arrivals was 0.0282 in local clock units, compared with 0.2043 for constant elapsed time. All 1,280 receivers agreed on the active history in each run.

## What failed or remains open

A static geometry with changing clock rates also fit those readings. A three-dimensional interpretation still needed tests at different bearings and depths using one calibration.

See `BALL.md` and `OBSERVER.md`.

## Source and records

[Complete package](unison_rise.tgz)

The 106 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py unison_rise --into replay-unison_rise
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
