# Row 2 · Can the native observers fix the energy above vacancy?

**Open on Reciprocal Seam. HOLD for submission.** The native repair holds the localized weak-lower component selected by its partner's reading. A separate apparatus resolves a sharply held mode and passes the 511 keV two-copy comparison on that apparatus. The test here asks whether the registered native records can identify an additive energy of one charged load relative to vacancy. They cannot. The result does not exclude a rest energy inferred from a different, independently calibrated observer record.

## What a receiving observer can distinguish

The observer at the end of a booked gateway can compare the received stock with its held reference. This detector really is sensitive to relative phase. On the registered diagonal analyzer `22-33`, the idle probability of the positive reading is **1/2**. A supplied quarter phase on only the two weak code levels changes it to **3/10**. A quarter phase on all five one-load levels leaves it at **1/2**. Both controls use the production detector function. Neither phase control is a native preparation for weighing rest energy.

For the complete booked menu, independently phase the outgoing one-load word by \(i\) and the returned word by \(-1\). Regenerate the actual compiler tables without changing any preparation, chart, clock setting or analyzer. All **904,320 held-reference probabilities** and **339,120 weak-sign correlations** agree to within \(10^{-12}\). The omitted sign probabilities are fixed by the binary marginals in the registered analyzer. These are complete conditional probabilities and correlations of the model, not shot counts. [Receipt](result.json) · [Replay](measure.py)

## Why more native bookings do not fix the zero

A vacancy has load zero. Each of the five colour or weak code levels has load one. The determinant double has load two. Every nonzero term of the **49** input columns of the native two-stock write preserves the sum of the loads. The exact check retains all **102** supported outcomes, including both collar outcomes. A booked swap transports the entire stock, and a local port pulse changes only its code at fixed load. The registered material hand compares two spatial modes of one load. The held code compares alternatives within load one, and the matched collar control compares double–vacancy with vacancy–double at total load two. Classical offers, reservations, failures and journal readback do not add a coherent phase reference between different total loads. [Specification](../../../SPEC.md)

Write \(N\) for the total load in the closed comparison, with every participant and reference included. A proposed energy dictionary \(E' = E + \lambda N\) keeps the vacancy reference fixed and shifts a single charged load by \(\lambda\). At fixed elapsed exposure, it multiplies amplitudes in each admitted total-load sector by a common phase. Interference between paths in that sector retains the same probabilities. A preparation randomly choosing sectors is a mixture of such unchanged records. Branch probabilities after classical feedback also agree, since each history acquires only a product of unit phases. Every work difference between two records of the same total load is unchanged. Using a calibrated aperture only on one path would instead be a physical differential drive. The proof concerns a common change of the energy dictionary, not that drive. [Machine-checked probability and work identities](NativeMassIdentifiability.lean)

A two-copy reading can detect a real interaction. However, if its blank-subtracted reading is exactly twice the one-copy energy, shifting that energy by \(\lambda\) shifts the pair by \(2\lambda\). Setting the one-copy reading to 511 keV by one scale gives 1,022 keV for the pair in both dictionaries. Thus additivity tests composition once the one-copy quantity is identified. It cannot itself identify the native energy being anchored. For example, compatible assigned one-copy values of 3 and 5 yield respective pair values 6 and 10 before the anchor. These numbers illustrate the freedom; they are not two measurements of a native rest energy.

## Row 2 decision

The official criterion asks for dynamic localization and a second successful prediction using just one 511 keV anchor. On the commissioned exchange apparatus, two independently selected compact sources give the second-use result. An adjacent control resolves a nonzero interaction. The complete untreated launches have zero overlap with the selected compact modes in that apparatus. Its inward transfer and the selection measurement are not ordinary primary service. The native localization result and the apparatus energy result cannot be joined by sharing the same source address. [Bounded work and release audit](../defect_comparison/electron_decision/criterion.json) · [Held-out two-source readings](../defect_comparison/electron_decision/ow02.json) · [Official criterion](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion)

A route past the obstruction needs a receiver record and a theorem tying it to the energy of that same native excitation. Examples are an independently calibrated energy balance with a reference whose energy cannot shift with the assayed load, or an independent motional or proper-time response with a proved rest-energy interpretation. The test must include the reference and any binding or field contribution. Neither the one 511 keV anchor nor a larger fixed-load sample discharges that premise. The exact obstruction is to the tested native record menu used as a vacuum-referenced additive calibration, not to every physical energy dictionary on every extension.

The [compact selection audit](../compact_selection/README.md) checks both endpoints at every indexed birth and every native terminal booking in the authenticated Level 202 core. Its finite exchange identity extends the zero-overlap result to every later exposure on the weighing apparatus.

## Replay

From the RER root:

```sh
study=model.candidate_laws.reciprocal_seam.openwave.row_02.native_mass_identifiability
OPENBLAS_NUM_THREADS=1 python -B -m "$study.measure" --verify
(cd Lean && lake env lean -DwarningAsError=true \
  ../model/candidate_laws/reciprocal_seam/openwave/row_02/native_mass_identifiability/NativeMassIdentifiability.lean)
```

With the experimental data checkout alongside RER, also verify the exact finite exchange comparison and the held-out detector banks:

```sh
bench=model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/electron_decision
python -B "$bench/criterion.py" --verify
python -B "$bench/ow02.py"
```

The bench checks the footprint descriptors against the archived hashes before accepting either formation.
