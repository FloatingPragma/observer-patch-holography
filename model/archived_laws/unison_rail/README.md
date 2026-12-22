# Unison Rail

## Rule and experiment

At each encounter the stronger of two outgoing beams determined whether a charge continued or reversed along a guide. We asked whether two voltage readings could weigh an isolated charge as it left rest.

## What worked

Between homes 261 and 263, the readings gave a weight of 0.433010 to 0.433017 in model units. Separate estimates from braking work and the stationary clock agreed.

## What failed or remains open

At four homes, successive visits used all three pairs of contacts. Fixed bearings would require an impulse, and the experiment did not account for the guide’s recoil.

See `THEORY.md` and `JUNCTION.md`.

## Source and records

[Complete package](unison_rail.tgz)

The 11 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py unison_rail --into replay-unison_rail
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
