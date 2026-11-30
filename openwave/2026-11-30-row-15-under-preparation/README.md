# OW-15 · Baryons: exact masses

**Preparation for a separate prospective OpenWave task. Full-row result filing is on HOLD.** The two tested energy rules miss the neutron when anchored on the proton. An absolute field-derived mass for either identified nucleon remains open.

Published criterion (static) — “938.3 / 939.6 MeV from the field”. The standing M10.4 entry tests Interval Echo. This preparation evaluates Mamenas–Visser. RER’s current local grade is **Open**. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L117) · [Published M10 cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L450) · [Row register](../../model/candidate_laws/mamenas_visser/openwave/assessments.json)

## What the observers compared

A single proton anchor on the two-mark face fixes a scale for each proposed repair cost. The other face then gives 987.60 MeV and 1091.11 MeV for the neutron. The corresponding 99% counting envelopes are 986.00–989.21 and 1088.05–1094.37 MeV. Both exclude the held 939.565 MeV. The proton anchor supplies the first number. [Experimental account](../../model/experiments/mamenas_visser_family_measurements/nucleons/mass/README.md) · [Energy-offset and calibration checks](../../model/experiments/mamenas_visser_family_measurements/nucleons/mass/test_mass.py)

A reversible splitting meter found zero connected work on the native product service. Independent additive energy offsets for either material word leave every compact-minus-fragment work count unchanged. This is an explicit indistinguishability argument for these observations.

## Level-202 observer records

The 10M face census supplies mass-blind neutral and positive material enrollments. It supplies neither an absolute formation-energy zero for the pair nor a calibrated two-mass measurement. Level-202 screen capacity alone does not determine the energy increments of these enrolled faces. [10M comparison and controls](../../model/candidate_laws/mamenas_visser/openwave/row_22/archive_colour_families/README.md) · [Run receipt](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_1000_sweep_run.json) · [Simulation card and ranged access](../../docs/research/LSS202_DATA.md)

## Smallest remaining test

Independently identify both nucleons. Measure field formation energies relative to a common vacuum with a clock or energy calibration fixed independently of either target mass. Test 938.3 and 939.6 MeV as held targets with propagated uncertainty. A per-word offset undetected by the reference would invalidate the absolute inference.

## Reproduction and custody

Use the RER evidence checkout at `5a012463eaf8404116e509783dc16146beb2fc9f`. The original acquisition and this retrospective replay use the candidate, observers and input domains recorded in the experimental account. The SHA-256 list covers the cited specification, measurements and selected source files. The Git revision fixes their remaining repository dependencies. Run from the RER checkout root. If using a clean evidence checkout, copy this preparation directory into its openwave/ directory before checking the digest list. [Evidence custody](EVIDENCE.sha256) · [Replay result](STATUS.json)

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.nucleons.mass --check
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families.measure
LC_ALL=C LC_CTYPE=C LANG=C shasum -a 256 -c openwave/2026-11-30-row-15-under-preparation/EVIDENCE.sha256
```

All nucleon calibration and breakup detector banks match.

## Separate OpenWave preparation

The prepared author-side change registers one prospective task against the pinned upstream base. It leaves scoring to the maintainers after a qualifying result. Each proposed task number must be refreshed against the then-current roadmap before filing. [Draft cover](PR_DRAFT.md) · [Proposed diff](upstream.patch) · [Checklist](CHECKLIST.md)
