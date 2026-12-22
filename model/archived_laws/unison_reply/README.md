# Unison Reply

## Rule and experiment

We ranked each contact using the load difference, the last electric reading and the sum of the two previous detector signs, counting a missing sign as zero. We tested whether all three possible reports at a home were needed to predict the next appointments.

## What worked

The three distinct prices predicted all 800 appointment lists on six reserved starts. With controlled offers, a sign at home 11 changed whether home 16 received a vacancy.

## What failed or remains open

A range of prices gave the same rankings. An ordinary report of the sign could account for the change at home 16, leaving coherent transfer unproven.

See `FORECAST.md` and `README.md`.

## Source and records

[Complete package](unison_reply.tgz)

The 137 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py unison_reply --into replay-unison_reply
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
