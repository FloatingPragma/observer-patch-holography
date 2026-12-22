# Row 9 source and acquisition provenance

The packet's [machine inventory](PROVENANCE.json) distinguishes immutable author-source baselines from local copied bytes and binds the adopted pin, platform words and snapshot. The official source is the 20-owner eleven-memory connected pair at `09f062f77f7f540f2783f128ae6314c5d8b818ea`, adopted in OpenWave pull request #749. The recent short, passive and interface checks use the author workspace based on `d1108910a827557d95858d0decd79e579af49b34` with their own per-file hashes. Copied links use the author's source topology. [Specification](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin) · [Decision](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md) · [Exact packet bytes](SHA256SUMS)

| Record | Sources and prior knowledge |
| --- | --- |
| Short source, light and charge | The route and full common dwell come from the independent Row 20 contact calibration. The compact end echo uses an independent isolated-return calibration on the chosen guard. The original parent and frequency aperture were chosen with Row 9 in view. The clock, source, charge, vacuum and contrast laws are stored with per-dependency hashes. [Source](../../../model/candidate_laws/interval_echo/openwave/row_20_electric/guard_echo/short/PROTOCOL.md) · [Release receipt](../../../model/candidate_laws/interval_echo/openwave/row_20_electric/guard_echo/short/results.json) |
| Regional probe | The two contact exposures at \(8\pi/31\) and \(16\pi/31\) are from the independent neutral pair experiment. A full ternary check and addressed restoration attach the probe to the same compact aperture and neutral vacuum branch. [Prior design](https://github.com/FloatingPragma/observer-patch-holography/blob/b2bd43af41f32891ea73ba78768e9978608db9e0/model/experiments/material_inertia/pair_spectrum/native_source_probe/PROTOCOL.md) · [Compact adapter](../../../model/candidate_laws/interval_echo/openwave/row_09_neutral/critical_emission/charge_current/compact.py) |
| Later far record | \(9n\) and the short release were development inputs. Both lengths, both signs, omitted read, source-cut and induced-mode results enter the same receipt. It records the digest of the consumed release result and of its own protocol. [Protocol](../../../model/candidate_laws/interval_echo/openwave/row_20_electric/guard_echo/short/FAR_PROTOCOL.md) · [Far receipt](../../../model/candidate_laws/interval_echo/openwave/row_20_electric/guard_echo/short/far.json) |
| Passive source | Native six/eight-dimer weak strands have a separate clock convention, 0.9340060076 conservative loss ceiling, matched native controls, restored sign meters and a failed continuous-opening arm. Computed raw centers, normalization drift and nonnegative intervals are separate. The receipt binds the independent parent and formation clocks and the native instrument. [Protocol](../../../model/candidate_laws/interval_echo/openwave/row_09_neutral/passive_signed_release/PROTOCOL.md) · [Passive receipt](../../../model/candidate_laws/interval_echo/openwave/row_09_neutral/passive_signed_release/results.json) |
| Independent short audit | The physical small-matrix comparator multiplies the compiled gates on 64 words and sums 8,189 distinct delay terms, independently of the long-guide covariance probability. It binds the actual short calendar, parity program, native validator, clock and absorber. [Oracle](../../../model/candidate_laws/interval_echo/openwave/row_09_neutral/passive_signed_release/short_echo_audit.py) · [Audit receipt](../../../model/candidate_laws/interval_echo/openwave/row_09_neutral/passive_signed_release/short_echo_audit.json) |

The exact archive separates computed full outcome laws, literal small-matrix actions, seeded clock counts and count rereads. The exploratory protocols and resulting bytes are local development evidence. [Earlier ordinary calendar](https://github.com/FloatingPragma/observer-patch-holography/blob/44104ae607c93382f6115181337e26846ac868d9/model/candidate_laws/interval_echo/openwave/row_20_electric/SCHEDULE_PROTOCOL.md) · [Original half-link parent protocol](https://github.com/FloatingPragma/observer-patch-holography/blob/280bb083d339b8fa82f217c6f4d123b0e79fa0a1/model/candidate_laws/interval_echo/openwave/row_09_neutral/critical_emission/PROTOCOL.md)

## Reproduce the archived records

From this packet directory:

~~~sh
python3 -I -B -W error headline.py
python3 -I -B -W error replay.py
~~~

These use standard Python and read the archived records. To recompute the native matrices, coherent spectra, instrument and controls, run from a matching author checkout with NumPy and SciPy available.

~~~sh
cd reverse-engineering-reality
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
short=model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short
row=model.candidate_laws.interval_echo.openwave.row_09_neutral
.venv/bin/python -B -W error -m "$short.measure"
.venv/bin/python -B -W error -m "$short.far"
.venv/bin/python -B -W error -m "$row.critical_emission.charge_current.compact"
.venv/bin/python -B -W error -m "$row.critical_emission.link_aperture.measure"
.venv/bin/python -B -W error -m "$row.passive_signed_release.measure"
.venv/bin/python -B -W error -m "$row.passive_signed_release.short_echo_audit"
.venv/bin/python -B -W error -m "$row.pinned_aperture" --check
~~~

The proposed held-out task defines a different source-and-time family and retains the prior results as development evidence. Exact owner-nominated public custody and upstream execution are unresolved. [Proposed task](TASK_DRAFT.md) · [Audit and checks](REVIEW.md)

