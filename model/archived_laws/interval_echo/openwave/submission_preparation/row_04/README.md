# OpenWave row 4 · Particle stability

**Local preparation · HOLD.** OpenWave still marks M10 row 4 **⚠️ Partial**
on the eleven-write M10.4 candidate. The strongest replacement is the
prepared spectroscopy load. Its earlier transport and wavelength task
supplies the deciding material independently of the rejected pair layout.
The local review supports the finite persistence claim on that replacement.
The proposed source is public RER commit `d1108910a`. The packet contains
the registration and reproduction patches for that commit. A full local
OpenWave clone rehearsed the task-first sequence on the exact public base.
Owner pin nomination, operative registration, its separate reproduction
receipt and release review remain open. [Pin and source inventory](PIN.md) ·
[Checklist](CHECKLIST.md) · [Local rehearsal](RECEIPT.json)
[Official cell][cell] · [Maintainer decision][decision] · [Reviewer brief](REVIEW.md)

The rejection concerns **why the controlling input was chosen**. M10.3
selected the coupling in a persistence sweep. M10.4 removed that dependence,
but the eleven seam records were chosen with the persistence target and
working interference pattern known. The current proposal keeps the same law
and board and replaces the material, excitation and reader. It asks about
one signed, dressed load. [Choice ledger][provenance] · [Frozen method][method]

The release observer reads a same-prefix signed two-tip click. A separate
receiver reads the physical tips after a preset free wait. The local click
effect is one eighth of the conserved signed-history projector. The 32
resolved preparations reproduce minimum raw click **0.124999937619** and
conservative signed weight **above 0.9999994989** for a first read at any
free exposure. Simulated launch draws separately give a simultaneous
99% lower bound **0.9941931338**, carried through the exact detector
identity. Removing one real tip reference only in flight makes all 32
runs fail the **0.98** gate at exposure 37. An independent calculation
kept signed and physical port readings separate at exposures 2,000,
4,096 and 65,536. The exact signed-effect identity carries the first-read
implication through any finite free wait. [Native proof and outcome banks][native] ·
[Complete changed-law receipt][controls] · [Independent late-window laws](WINDOW.json)

## Reproduce locally

From the workspace root, use Python with NumPy and SciPy.

```sh
reverse-engineering-reality/.venv/bin/python -B -W error openwave/row_04/replay.py --public-source
```

The offline wrapper exports the 46 bound files from the public source
commit, recomputes the headline and verifies the coherent control. Add
`--check-platform` to fetch the two exact OpenWave base blobs, apply both
local patches in order and run the staged scripts. The wrapper without
`--public-source` replays the original bundle and its historical patches.
[Replay driver](replay.py) · [Public-source replay](PUBLIC_REPLAY.json)
· [Original bundle replay](results.json)

The bounded headline and independent late-window check also run offline
against a local copy of the frozen inputs.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -B -W error openwave/row_04/headline.py /path/to/RER
python -B -W error openwave/row_04/audit_window.py /path/to/RER --check openwave/row_04/WINDOW.json
~~~

For the full local platform rehearsal, point the driver at clean copies
of RER at <code>d1108910a</code> and OpenWave containing
<code>c9b5707</code>. It creates a disposable platform checkout, verifies
both patches, runs the native source controls and checks the late
predictions. [Local commands and outcome receipt](RECEIPT.json)

~~~sh
python -B -W error openwave/row_04/rehearse.py /path/to/RER /path/to/OpenWave
cd openwave/row_04
LC_ALL=C shasum -a 256 -c MANIFEST.sha256
~~~

The registration patch identifies a known-result reproduction. The second
patch carries a preflight and the proposed pin declaration. A registered
execution receipt is a separate artifact. The full-credit draft cell is
conditional on that workflow and review. [Task draft](TASK_DRAFT.md) ·
[Registration patch](01-row-04-registration.patch) ·
[Reproduction patch](02-row-04-reproduction.patch) · [PR draft](PR_DRAFT.md) ·
[Draft cell](CELL.md) · [Method](METHOD_NOTE.md) · [Guidelines][guidelines]

The local scope and immutable terms are collected in the [design ledger](DESIGN.md),
[clause assessments](CLAUSES.md), [control rules](CONTROLS.md),
[machine terms](PREREG.json) and [repository check record](CHECK_RECEIPTS.json).

[cell]: https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/MODELS.md#L438
[decision]: https://github.com/openwave-labs/openwave/pull/754
[provenance]: ../../reverse-engineering-reality/openwave/interval_echo/preparation/row_04/PROVENANCE.md
[method]: ../../reverse-engineering-reality/openwave/interval_echo/row_04/spectroscopy_release/METHOD_NOTE.md
[native]: ../../reverse-engineering-reality/model/candidate_laws/interval_echo/openwave/row_04_spectral/provenance/README.md
[controls]: ../../reverse-engineering-reality/openwave/interval_echo/preparation/acceptance_review/reference_control.json
[release]: ../../reverse-engineering-reality/openwave/interval_echo/preparation/acceptance_review/README.md#row-4-release-materials
[draft]: ../../reverse-engineering-reality/openwave/interval_echo/preparation/acceptance_review/ROW_04_PR.md
[guidelines]: ../../reverse-engineering-reality/docs/OPENWAVE_SUBMISSION_GUIDELINES.md
