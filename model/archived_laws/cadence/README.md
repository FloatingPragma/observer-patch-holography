# Cadence

## Rule and experiment

Each contact couples its electric reading and the difference between nearby corner readings to a fresh qubit, then records a binary measurement. We tested how the resulting correlations vary with a region’s boundary and with distance.

## What worked

For observer 0, the correlation between held-out mutual information and boundary size was 0.94819. The correlation with volume was only 0.09780.

## What failed or remains open

The opposite observer’s boundary correlation was 0.93503, below the 0.94 target. The short-chord ratio of 1.4627 also fell outside the accepted range of 0.80 to 1.25.

Sources include `README.md` and `receipt.json`.

## Source and records

[Complete package](cadence.tgz)

The 22 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py cadence --into replay-cadence
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
