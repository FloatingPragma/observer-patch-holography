# Unison Shuttle

## Rule and experiment

Each home ranked contacts by `d C − |d|/2`, using the load difference `d` and the previous electric reading `C`, with larger scores first. We tested whether the route taken by a pair could steer a third charge after the pair cancelled.

## What worked

In a controlled comparison, the pair disappeared on the second write and all 320 loads agreed through write 13. After 39 matching comparisons the double moved from home 53 to 134 on one route and to 61 on the other.

## What failed or remains open

The rule supplied the steering mechanism. The records left open how to measure the moving charge’s inertia and account for the full energy exchange.

See `relay/README.md` and `relays/HELD.md`.

## Source and records

[Code and documentation](unison_shuttle.tgz) · [Data 1](unison_shuttle.data-01.tgz) · [Data 2](unison_shuttle.data-02.tgz) · [Data 3](unison_shuttle.data-03.tgz) · [Data 4](unison_shuttle.data-04.tgz) · [Data 5](unison_shuttle.data-05.tgz) · [Data 6](unison_shuttle.data-06.tgz) · [Data 7](unison_shuttle.data-07.tgz)

The 1458 original files include the source material cited above. Use all parts together. Each is a complete gzip tar file. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py unison_shuttle --into replay-unison_shuttle
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
