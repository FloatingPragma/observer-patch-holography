# Row 2 · A localized charged reading selected by native repair

**Observation comes first.** A receiver sees a localized response when a repeatable charge-and-load reading is confined to one of its measured apertures. Here the two endpoints agree that a double and a vacancy became two singles. Their signed electric records resolve one charged and one neutral single. Later ordinary contacts read the formed single at the same aperture and report zero transfer. The rule holds that reading through the tested primary histories. Proper rest in the observer’s reconstructed continuum and rest energy on this same response remain open. [Production record definitions](../../../coupled/row_schema.json) · [Electric comparisons](../../../SPEC.md#electric-seams)

## Two small Level 202 camera cuts

The current Large Defect Collider replays every eligible birth and later quiet contact in two preserved Level 202 camera cuts. Each camera contains 10,210 observers. The Rust kernel resolves both reciprocal endpoint records, all admitted birth branches and the later charge-preserving contacts. The table keeps only births whose two endpoints and incident records can be checked in the camera.

| Camera | Fully witnessed births | Charged single at a former vacancy | Born charged singles seen in a later quiet contact | Later quiet contacts at the charged aperture | Booked moves into a vacancy and back |
| --- | ---: | ---: | ---: | ---: | ---: |
| Face field | 419 | 196 | 278 | 408 | 5 |
| Neutral-daughter camera | 415 | 205 | 250 | 367 | 2 |
| Level 2 complete sphere, geometry control | 20 | 12 | 14 | 20 | 0 |

The 775 later contacts in the Level 202 cameras report zero transfer at both ends. For example, observer **1569296118** starts vacant. In the depth-5 comparison with **1569296124**, it records one load and a gain of $-e$. In the subsequent depth-14 contact with vacancy **1569296119**, it still reports the single and both ends read zero current. On the separately booked exchange-and-return branch, that same vacant neighbour receives the charge and sends it back. The original observer’s outward seam reads $0\to+e\to0$. The sign-reversed copies agree. Withholding ordinary repair and swapping the initial double and vacancy both fail to produce a charged single. This shows where the charged *one-load response* comes from. The pair’s total charge was already present on the double. [Camera receipts](camera.json) · [Current LDC camera source and manifest](https://github.com/muellerberndt/large-defect-collider/tree/781311572d7cbc1aaa953a3f1ebad843a28948c5/docs/LSS/data/player-electric)

## Fresh slice replay and larger halo control

Two native acquisitions use the certified Level 202 central wiring, a radius-32 core of 1,585 observers, and seeds `2026120202` and `2026120302`. The primary receiver and signed electric binaries have the source digests from the registered electric release. Repeating with 96 and 160 halo rings gives byte-identical material and electric records on the core for each seed.

| Seed | Strict births with both endpoints in core | Charged single formed at the former vacancy | Born charged singles with a later quiet contact | Later contacts at the charged aperture | Pairs with two later quiet contacts at each end |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2026120202 | 68 | 35 | 50 | 77 | 9 |
| 2026120302 | 72 | 39 | 48 | 68 | 9 |

The primary archive gives an ordered strict receipt, later accepted quiet receipts and the settled sharp charge measurement. A later contact reads the single and contributes zero signed flux. The exact completed quiet operation returns the same stock on every supported branch, which carries the settled charge reading back through these contacts. The depths order measured dependencies. Physical clock durations and effective spatial radii were outside this acquisition. [Signed records and source digests](pilot.json) · [Independent archive reader](measure.py)

## Verify against the full current electric slice

Two independent readers checked the manifest and agreed on all **577,724** strict births with both endpoints in the radius-3,000 reporting core. In **288,965** of these, the newly charged single was at the formerly vacant endpoint. The charged aperture had **546,053** later ordinary contacts with agreed zero current. In **48,262** births, both endpoints had two later ordinary contacts. These totals exclude births with only one reporting endpoint. [Authenticated census](full-r3000.json) · [Registered Level 202 run](../../../RUNS.md#level-202-central-observer)

The public radius-3,000 manifest now matches the digest used by both readers, and the public query endpoint reports the same electric release. The separately pinned LDC cameras supply the small inputs for the bounded replay above. [Public run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) · [Public query coverage](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000)

## What the 511 keV anchor still needs

The commissioned compact-mode experiment predicted 1,022 keV for two separated copies using one 511 keV anchor. It read 1,021.62 keV with simultaneous 99% interval 997.62–1,045.62 keV. That instrument adds an inward transfer and a local selection. Native gateway launches have zero overlap with its weighed compact mode in the declared homogeneous exchange apparatus. The comparison establishes a result on that instrument’s mode. [Two-copy acquisition](../defect_comparison/electron_decision/README.md) · [Compact access audit](../compact_selection/README.md)

The current quiet, strict and booked electric operations conserve total material load $N$. The signed electric readings tell the observers where charge went. Changing a proposed energy by $\lambda N$ preserves the probabilities and work differences in the admitted fixed-load comparisons while changing the assigned energy of one occupied aperture relative to vacancy. A load-only work meter also gives the same answer to both native electric heralds because both record two singles. To use 511 keV on this same tag, the observers need an independently calibrated reference sensitive to that difference, or a calibrated kinetic response on a common mass shell. An independent two-copy energy measurement can then test the anchored prediction with the interaction and reference included in the balance. [Proved energy ambiguity](../native_mass_identifiability/README.md) · [Finite mass-shell inference](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

Build the current LDC executable and check its camera outputs from the RER root. The current public inputs were verified at LDC commit `781311572d7cbc1aaa953a3f1ebad843a28948c5`.

```sh
cargo build --offline --release --manifest-path ../large-defect-collider/Cargo.toml
study=model/candidate_laws/reciprocal_seam/openwave/row_02/electric_localization
python3 -B "$study/camera.py" ../large-defect-collider ../large-defect-collider/target/release/lss
```

For the clipped pilot, use the registered electric-release source bundle, the certified Level 202 geometry directory, its `ports.u8` and the [historical material certificate](https://github.com/FloatingPragma/observer-patch-holography/blob/0db5840217abe863e8afdc28a643a13f00183b2e/model/candidate_laws/reciprocal_seam/runs/level202-r3000/level202-central.json). The acquisition refuses different native producer digests. Run from the source bundle’s RER root with the required Python and C++ dependencies installed.

```sh
PYTHONPATH="$PWD" python3 -B "$study/acquire.py" "$MATERIAL" "$PORTS" "$CERTIFICATE" "$OUTPUT"
python3 -B "$study/measure.py" "$OUTPUT"/r128-s2026120202 "$OUTPUT"/r128-s2026120302 \
  "$OUTPUT"/r192-s2026120202 "$OUTPUT"/r192-s2026120302 --verify "$study/pilot.json"
```

The full archive reader accepts a run manifest with `--manifest` and authenticates its raw inputs before counting.
