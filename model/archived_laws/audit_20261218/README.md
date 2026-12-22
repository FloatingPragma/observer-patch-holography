# Observer record audit of 18 December 2026

## Rule and experiment

We audited six candidate laws against ten criteria by checking which reports a receiver had before issuing a forecast. To test what those forecasts used, we also removed readings or changed records before replay.

## What worked

On an independent 1,280-home Unison run, forecasts issued before the target reports arrived reduced mean error by 2.01% across 27 projections compared with predicting zero.

## What failed or remains open

Four of seven frequency groups had larger errors, and a classical explanation remained viable. No candidate met all ten criteria on one preparation.

Sources include `README.md` and `UNISON.md`.

## Source and records

[Complete package](audit_20261218.tgz)

The 21 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py audit_20261218 --into replay-audit_20261218
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
