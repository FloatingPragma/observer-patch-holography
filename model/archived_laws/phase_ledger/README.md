# Phase Ledger

## Rule and experiment

Each home records load changes, repairs and swaps, then merges entries from its neighbours by origin and round. We checked whether receivers could reconstruct those events and separately tested waves in a circuit of repeated phase rotations.

## What worked

On Levels 1 and 2, observers recovered all 4 and 14 strict repairs respectively. They also recovered all 16 and 85 swaps on ties.

## What failed or remains open

The propagation test used separately prepared detector ensembles. A field prediction from the settling journal itself remained unverified.

Sources include `README.md` and `receipt.json`.

## Source and records

[Complete package](phase_ledger.tgz)

The 15 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py phase_ledger --into replay-phase_ledger
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
