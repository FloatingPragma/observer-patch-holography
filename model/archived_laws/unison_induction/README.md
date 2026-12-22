# Unison Induction

## Rule and experiment

Each crossing writes an extra unit of flux and the local meter changes the amplitudes of later crossings. We tested whether current and relative phase readings could predict where the carrier would be captured.

## What worked

On 1,024 early launches, the mean charge estimates were −1.003 at launch and −1.046 at reception. The measured charge and phase together predicted deposits at home 6 better than an even split on 2,048 withheld launches.

## What failed or remains open

Removing the free phase turn changed no reading on an isolated route. That phase could not independently weigh the excitation in this experiment.

Sources include `README.md` and `LAW.md`.

## Source and records

[Complete package](unison_induction.tgz)

The 17 original files include the source material cited above. Run this from the repository root to verify the checksums and unpack into a new directory.

```sh
python model/archived_laws/restore.py unison_induction --into replay-unison_induction
```

[Archive and dependencies](../README.md) · [Checksums](../manifest.json)
