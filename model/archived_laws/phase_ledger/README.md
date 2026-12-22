# Phase Ledger

## Rule and experiment

Each home records load changes, repairs and swaps, then merges entries from its neighbours by origin and round. We checked whether receivers could reconstruct those events and separately tested waves in a circuit of repeated phase rotations.

## What worked

On Levels 1 and 2, observers recovered all 4 and 14 strict repairs respectively. They also recovered all 16 and 85 swaps on ties.

## What failed or remains open

The propagation test used separately prepared detector ensembles. A field prediction from the settling journal itself remained unverified.

Sources include `README.md` and `receipt.json`.

## Source and records

The [original checkout](https://github.com/FloatingPragma/observer-patch-holography/tree/4d3146a12941fea80086e9f89e8f69ee3890fb17/model/candidate_laws/phase_ledger) contains all 15 source and record files. See the [replay instructions](../README.md#recover-the-original-files).
