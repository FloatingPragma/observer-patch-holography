# OW-17 · Nuclear structure

**Mamenas–Visser Partial. Full-criterion filing HOLD.** A pair formed at one specified dimer emits either of two clock energies into a cold receiver. The daughter identifies the emitted line. A one-visit transfer probability of one half, a cold absorbing output and fresh receivers fix the complete first-emission law. Across twelve compositions, identifying the independently read pulse response with separation energy and calibrating to deuterium predicts at most 4.4491324 MeV. Every held three- and four-nucleon threshold exceeds that prediction. An independently identified isotope, its intrinsic separation and excitation energies, and a halo-specific outgoing product and lifetime still require a common calibrated source. [Criterion and official cell](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L452) · [Method](METHOD_NOTE.md) · [Clause assessment](CLAUSES.md)

## Reproduce the row

From this packet with Python 3.12, NumPy and SciPy, run the following. The first command verifies every file. The second executes the author’s actual instrument from an isolated copy of the bundled code. The third runs a separately written calculation. All three are offline.

~~~sh
python3 -B verify_manifest.py
python3 -B replay.py
python3 -B replay.py --cross-review
~~~

Use `python3 -B replay.py --full` to include the native source and joint-meter calibrations. With `--mutate`, the first changed physical operation reaches the native failure gate and exits with status 1. The saved results stay read-only. The exact commands, measured timings, Python libraries and all failure outputs are included. [Replay plan](COMMANDS.json) · [Clean results](VALIDATION.json)

## Evidence and filing

The source archive opens into a normal repository layout. The full scientific note for this row is `model/candidate_laws/mamenas_visser/openwave/row_17/daughter_spectroscopy/README.md`. The count acquisition, named controls, checked Lean lemmas and independent review code are alongside it. The common proof is `model/candidate_laws/mamenas_visser/openwave/observer_metrology/joint_inventory/README.md`. The preceding review archive retains its original signed manifest. [Current study sources](source.tar.gz) · [File-by-file provenance](SOURCE_MAP.json) · [Previous packet](PREVIOUS.tar.gz)

Official M10 scores Interval Echo at the existing public pin. This local result applies to the separate Mamenas–Visser law. [Independent review](REVIEW.md) · [Submission checklist](CHECKLIST.md) · [Local draft](PR_DRAFT.md) · [Simulator](SIMULATOR.md)
