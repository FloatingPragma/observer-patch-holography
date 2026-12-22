# Accord

## Rule and experiment

At each contact both homes probe their memories, and each positive answer advances a local clock. When both approve, the homes balance their loads and swap memories if the loads change, letting us test which memory predicts the next tick.

## What worked

Across 3,420 answers from 20 homes, moving the memory improved the log likelihood by 46.22 nats over leaving it in place and 16.70 over resetting it.

## What failed or remains open

Resetting did slightly better on home 0’s 171 answers alone. Two clocks built from the same exchanges can shift in opposite directions, leaving a common gravitational slowing unestablished.

Sources include `README.md` and `audit.json`.

## Source and records

[Complete package](accord.tgz)

The 39 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py accord --into replay-accord
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
