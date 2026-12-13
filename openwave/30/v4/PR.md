# OW-30 · A matter wave on five cells

**HOLD · Partial locally · Expected ⚠️ on registered Reciprocal Seam v4.** This draft requests no credit, filing or pin change. The [independent checks](REVIEW.md) cover a finite prepared guide. The official [Interval Echo entry](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L467) remains separate.

[Try the experiment](https://floatingpragma.ai/experiments/reciprocal-seam-v4-openwave-30.html) · [Actual law](https://github.com/FloatingPragma/observer-patch-holography/blob/fc085f07d5b4ac7c0c0f4adf4e438a97999e6bd1/model/candidate_laws/reciprocal_seam_v4/SPEC.md) · [Source and scope](PIN.md) · [All records](https://github.com/FloatingPragma/observer-patch-holography/blob/fc085f07d5b4ac7c0c0f4adf4e438a97999e6bd1/model/candidate_laws/reciprocal_seam_v4/openwave/row_30/waves.json) · [Replay inputs](data/waves.json) · [Reviewer checklist](CHECKLIST.md)

The [dynamic criterion](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L136) asks for “emergent ω² = k² + m² for matter waves”. We tested the relation directly on a negative charge with matched clocks and a separate spatial phase reading in supplied cell units. We use m for the measured half-gap and express inverse length in frequency units with a neutral transfer calibration.

## What observers compare

Ten holders form five pairs. After two local counts the middle and next pair can measure the relative phase of their charge amplitudes. On other copies the middle pair asks whether the charge returns to each of three prepared combinations after two and four counts. Every departure counts against its return. The sum of the three frequencies determines a temporal oscillation. The [method note](METHOD_NOTE.md) shows how to recover both numbers from the recorded probabilities.

At twelve signed settings on two backgrounds, the largest discrepancy in squared frequency is below .034% relative to the prediction from the zero-envelope frequency and independent speed. At four settings with |k| = .4 the discrepancy exceeds .59%. The distinct ordered-exchange prediction accounts for both ranges. Marking the starting cell destroys the spatial signal. Keeping only the electric phases preserves that signal while removing the timing dependence. One disabled end contact can spoil the second time reading without changing the first.

The field that opens the gap, guide, matched clocks, reference speed calibration, coherent source, readout and short frequency branch are supplied. A local phase gradient is resolved over a fraction of an envelope cycle. This does not establish a freely selected massive particle, an absolute rest energy, a continuum law at all scales or dynamics on a reconstructed three-dimensional space. The [scope and controls](CLAUSES.md) limit the mark.

## Offline check

From the repository root run `python3 -I -B openwave/30/v4/headline.py` with Python 3.10 or later. The [script](headline.py) reads only the [reduced data](data/waves.json) by default. It rebuilds all visits, counts every outcome and prints the discrepancies. See [run record](RECEIPT.json), [checksums](MANIFEST.sha256) and [proposed cell](CELL.md). The evidence is retrospective and the upstream task and release review remain open.
