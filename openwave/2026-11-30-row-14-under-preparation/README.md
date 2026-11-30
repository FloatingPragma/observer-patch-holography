# OW-14 · Baryons: mass ordering + charge profile

**Preparation for a separate prospective OpenWave task. Full-row result filing is on HOLD.** Two repair costs order the nominated neutral face above the charged face. The held electric-profile comparison has the opposite mean-square-radius sign to the neutron.

Published criterion (static) — “m_n > m_p; positive core, negative shell”. The standing M10.4 entry tests Interval Echo. This preparation evaluates Mamenas–Visser. RER’s current local grade is **Partial**. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L116) · [Published M10 cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L449) · [Row register](../../model/candidate_laws/mamenas_visser/openwave/assessments.json)

## What the observers compared

On the same one-mark material reference the nominated faces read 0 and +1. The squared-mismatch cost ratio is 1.05257–1.05259 across labs and the angular-work ratio is 1.16289–1.16291. Calibrating the repair-centred spatial ruler on the proton gives held neutral mean-square radii +0.03587 and +0.03599 fm². The neutron comparator has a negative signed mean-square radius. A radial second moment alone also leaves the distribution of positive and negative charge across shells unresolved. [Experimental account](../../model/candidate_laws/mamenas_visser/openwave/row_16/README.md) · [Finite implication](../../model/candidate_laws/mamenas_visser/openwave/observer_metrology/charge_radius/ChargeRadius.lean)

Changing the repair-cost definition changes the mass ratio on the same faces. The positive neutral radius on a proton-calibrated ruler and the different cost readings limit the claimed physical interpretation.

## Level-202 observer records

The 10M one-mark and two-mark faces offer reproducible neutral and positive material preparations relative to the one-mark reference. Their tag readings identify useful enrollment addresses for a signed shell measurement. No transfer of the level-13 profiles or rest-energy ordering to these 10M faces is established. [10M comparison and controls](../../model/candidate_laws/mamenas_visser/openwave/row_22/archive_colour_families/README.md) · [Run receipt](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_1000_sweep_run.json) · [Simulation card and ranged access](../../docs/research/LSS202_DATA.md)

## Smallest remaining test

On a single independently identified pair, compare vacuum-referenced rest energies on one clock and signed electric charge in radial bins on one length calibration. Keep the centre and bin boundaries fixed before unblinding. Require both the heavier neutral baryon and resolved positive-core/negative-shell profile on that material.

## Reproduction and custody

Use the RER evidence checkout at `5a012463eaf8404116e509783dc16146beb2fc9f`. The original acquisition and this retrospective replay use the candidate, observers and input domains recorded in the experimental account. The SHA-256 list covers the cited specification, measurements and selected source files. The Git revision fixes their remaining repository dependencies. Run from the RER checkout root. If using a clean evidence checkout, copy this preparation directory into its openwave/ directory before checking the digest list. [Evidence custody](EVIDENCE.sha256) · [Replay result](STATUS.json)

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.charge_radius --check
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families.measure
LC_ALL=C LC_CTYPE=C LANG=C shasum -a 256 -c openwave/2026-11-30-row-14-under-preparation/EVIDENCE.sha256
```

The signed radii, forward spectra and joint charge/colour counts reproduce. The nucleon mass-cost banks also reproduced in the row-15 check.

## Separate OpenWave preparation

The prepared author-side change registers one prospective task against the pinned upstream base. It leaves scoring to the maintainers after a qualifying result. Each proposed task number must be refreshed against the then-current roadmap before filing. [Draft cover](PR_DRAFT.md) · [Proposed diff](upstream.patch) · [Checklist](CHECKLIST.md)
