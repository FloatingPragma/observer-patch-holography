# Unison Latch

## Rule and experiment

When a vacancy met a double, we transferred one unit and flipped the sign of the component in which both clock hands occupied the doublet. We tested whether the two hands gave the predicted joint signs before both reset at the close.

## What worked

On one controlled opening, 447 of 512 trials gave the requested sign parity. Removing the phase change brought the correlation score close to zero in a separate detector scan.

## What failed or remains open

The simulator supplied joint sampling and the two clock frequencies. The measurements left detector separation, clock calibration and the source of the field energy unresolved.

See `RULE.md` and `README.md`.

## Source and records

[Code and documentation](unison_latch.tgz) · [Data 1](unison_latch.data-01.tgz) · [Data 2](unison_latch.data-02.tgz)

The 371 original files include the source material cited above. Use all parts together. Each is a complete gzip tar file. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py unison_latch --into replay-unison_latch
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
