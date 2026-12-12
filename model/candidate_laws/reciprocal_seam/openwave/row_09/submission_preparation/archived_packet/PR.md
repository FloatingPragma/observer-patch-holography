## M10.<n> · Row 9 · Neutrinos (neutral states)

**Draft · HOLD · no mark requested.** On the Reciprocal Seam candidate the law's own unbooked service turns a prepared double beside a vacancy into two load-one stocks at every strict seam of the complete spheres of Levels 1 to 4, and the two endpoint owners with a closed cut read one of the two products at charge zero through the declared charge table.

- **Local grade: Partial on one clause**, by the [adjudication of 10 December 2026](../../model/candidate_laws/reciprocal_seam/openwave/AUDIT_20261210.md#adjudication-of-rows-08-09-19-and-24), confidence medium. The clause is "charge-0 states" among the products of a conversion that no booking drives.
- **Expected OpenWave mark: 🚧.** The zero is an entry of the declared charge table: under another table the same write reads two halves with identical load and collar records. No criterion of the record can fail on a kernel that implements the specification, so the record shows custody and completeness and no outcome.
- **Criterion**, from the [simplest-test table](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#simplest-test-per-criterion): "light charge-0 states released in decays".
- **Requested decision:** none while the row is on HOLD.

### What the observers record

At a strict seam the two endpoint owners read loads (2, 0) before the service and (1, 1) after it, and a repeat of the input has probability 0. With probability 1/2 the owner of the former vacancy records an occupied stock with no change of its closed cut. With probability 1/2 a charge of −e crosses the seam, and the stock left at the parent reads zero through the table. The cut around the pair is unchanged in both. Later services of the law leave both products unchanged, and stable inputs release nothing: all 102 quiet seams of Level 1 return their input. [Record](../../model/candidate_laws/reciprocal_seam/openwave/row_09/released_neutral/README.md) · [receipt](../../model/candidate_laws/reciprocal_seam/openwave/row_09/released_neutral/released-neutral.json) · [earlier flux and daughter record](../../model/candidate_laws/reciprocal_seam/openwave/row_09/FLUX_DAUGHTER.md)

### What is open

- **Light.** Lightness is unreadable on the native records: shares of 1/1000 and of 1/2 for the neutral give identical records ([finite theorem](../../model/candidate_laws/reciprocal_seam/openwave/row_09/NeutralRelease.lean)).
- **Released.** No service of the law moves the neutral beyond the seam of its birth.
- **In decays.** The parent is a prepared pair of a double and a vacancy that converts once at settlement. It has no rest energy and no lifetime on record, and 9 of the 12 prepared doubles of Level 1 never convert.

### What would move the row

A reading that differs between a light and a heavy neutral on the registered law, a registered operation that carries the neutral away from its birth seam, and a parent identified as a state with its own energy. The [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_09.md) gives the chain and its first experiment.

### Replay

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_09.released_neutral.released_neutral --verify
python3 -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_09/released_neutral/test_released_neutral.py
```
