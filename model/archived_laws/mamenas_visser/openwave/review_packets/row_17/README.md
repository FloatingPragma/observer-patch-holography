# OW-17 · Nuclear structure (levels, halos)

**Official M10 🚧. Local Mamenas–Visser Partial. Full-criterion submission HOLD.** On November 29, 2026, OpenWave still scored the Interval Echo M10.4 candidate. Its November 25 decision concerned row 4. [Current cell](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L452) · [Maintainer decision](https://github.com/openwave-labs/openwave/pull/754)

Pair and trimer return amplitudes beat separated fragments. Undoing each posted turn, or tagging the marks in the other sector, gives a mean first exterior crossing of 60/17 cycles. A deuterium-calibrated energy trial predicts only 0.630236 MeV for tritium. Binding across identified species, excitation energies and a calibrated halo decay on the same material remain open. [Method](METHOD_NOTE.md) · [Clause assessment](CLAUSES.md)

## Replay

From this extracted packet, use Python 3.12 or later. The short replay uses only the standard library. Every verification command reads the stored evidence.

```sh
python3 -B verify_manifest.py
python3 -B headline.py
python3 -B audit_check.py
```

`python3 -B headline.py --mutate` exits 1 on the changed law. `--emit` prints the complete receipt to standard output. [Verified execution](VALIDATION.json) · [Simulation](SIMULATOR.md) · [Code, inputs and origins](SOURCE_MAP.json)

For the larger author acquisition and native six-level checks, unpack `source.tar.gz` into a fresh directory and run the commands below inside it with the scientific Python versions in VALIDATION.json. The archive includes the transitive local imports and original data used by the replays. The Lean files are proof sources for use with the project’s Mathlib environment.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -B -m model.candidate_laws.mamenas_visser.openwave.row_17 --check
python3 -B -m model.candidate_laws.mamenas_visser.openwave.retained_source_check 17
```

[Known choices](CHOICES.md) · [Controls](CONTROLS.md) · [Local review draft](PR_DRAFT.md) · [Independent review](REVIEW.md) · [Submission checklist](CHECKLIST.md)
