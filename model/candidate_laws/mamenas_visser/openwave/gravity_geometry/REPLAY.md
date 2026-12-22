# Reproduce the Mamenas–Visser gravity and geometry experiments

Run the commands below from the RER repository root. In a fresh checkout, create a Python 3.12 environment at `.venv` and install the dependencies with `.venv/bin/python -m pip install -r model/requirements.txt matplotlib==3.11.2 camb==1.6.6`. Build the RER Lean library with `lake exe cache get` followed by `lake build` in `Lean/`. The reference environment used Python 3.12.6. The paper-heading check uses Poppler’s `pdftotext`. The complete USB detector recount and the native signal experiments use a C++ compiler. [Pinned packages and inputs](inputs.json) · [Python model requirements](../../../../../model/requirements.txt) · [Lean build](../../../../../Lean/README.md#build)

```sh
packet=model/candidate_laws/mamenas_visser/openwave/gravity_geometry
.venv/bin/python -B "$packet/replay_four_rows.py"
```

For the complete gravity research packet, including the eight twelve-link paths, the modular-source measurement, the independent galaxy and lensing comparisons and the related wave rows, use the combined entry point. The portable run uses the included outcome arrays and the measured path geometry, reacquires the independent probe with the collar at the midpoint, and checks the bundled ordinary cell, RER's survey data and the Lean build. The full acquisition also requires the formation USB. Adding `--full-usb` verifies every original archive byte and recounts the detector tables. [Native signal study](native_signal/README.md) · [Galaxy comparisons](row19_overlap/astronomical_identification/README.md) · [Combined replay](replay_research.py) · [Recorded verification](research-verification.txt)

```sh
.venv/bin/python -B "$packet/replay_research.py" --portable
.venv/bin/python -B "$packet/replay_research.py"
```

The four-row replay checks the source hashes, paper headings and measurement bindings, then builds the five Lean modules that contain the seven cited formal statements. It then regenerates the local readings, independent numerical reductions and Lean implications for overlap charge, stationarity, clocks, lensing and the cosmic scale. The spherical-dust clock-pair control reruns on the construction named in the gravity paper. Its original evidence remains attributed to that construction. The screen calculation also tests the conditional depth-202 formula. The replay includes the later tests of bulk and boundary balance, a live ruler, the price of local repair and the multi-epoch signal instruments. Use `--baseline-only` or `--supplements-only` to run those groups separately. Each row report identifies the native source measurements and any remaining physical identification. [Theorem numbers and original hashes](paper-theorems.json) · [Four-row replay](replay_four_rows.py) · [Four-row results](FOUR_ROW_REPORT.md)

## Data

Set `MV_ARCHIVE` to the directory containing the original `manifest.json`, `protocol.json`, and the `L*.internal`, `L*.external` and `*.npz` formation records if the disk is mounted in a different location. The default is `/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129`. The formation payload is 41,985,358,014 bytes. The baseline recorded RER revision `53732ce987d06eac90fadf7c7e46b23693bc310c`. The canonical replay used `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3` and the working research files in this directory. The verification checks the law, sources and external inputs by their content hashes. The repository includes the law, archive reader, generation methods, reduced observation arrays and data fingerprints. The complete formation files are a separate data input. [Formation experiment and archive specification](../../../../experiments/mamenas_visser_formation/README.md) · [Source and archive binding](inputs.json)

The DESI DR2 BAO observations and covariance come from the RER copy of the survey likelihood. The chronometer calculations use the RER capacity-readback code. The price comparison uses the source-only RC-LOAD certificate recorded with the earlier horizon calculation and the independently stored branch certificate. These are comparisons with the stated mathematical price equations. Measurements in another candidate law earn no Mamenas–Visser row credit. The package includes the small chains of selected DESI columns and the supernova analysis data used for offline replay. The row-28 survey report documents how to recheck the upstream survey products and their hashes. [DESI BAO data](../../../../../code/cosmology/paid_trail_bao/desi_gaussian_bao_ALL_GCcomb_mean.txt) · [Branch certificate](../../../../../code/capacity_readback/manifests/n_closure_branch_certificate.json) · [Pricing certificate](../../../interval_echo/openwave/row_28_acceleration/anchor_calibration/rc_load_source_only_certificate.json) · [Survey projections and original sources](row28_level/observer_comparisons/README.md)

## Focused checks

```sh
packet=model/candidate_laws/mamenas_visser/openwave/gravity_geometry

# Verify the paper's seven numbered implications and the screen formula.
.venv/bin/python -B "$packet/check_paper_chain.py"

# Replay the multi-epoch instruments and check Lean using the included records.
.venv/bin/python -B "$packet/expansion_history/replay.py" --portable

# Check the interior source on the bundled level-zero gate and detector inputs.
env -u MV_ARCHIVE .venv/bin/python -B "$packet/row26_stationarity/interior_balance/replay.py"

# Recompute the fixed screen comparison on the bundled DESI chain columns.
.venv/bin/python -B "$packet/row28_level/posterior.py"

# Reproduce the earliest source, clock, radar, stress and astronomy comparisons.
.venv/bin/python -B "$packet/replay.py"

# Additionally read every byte and recount the original USB detector pairs.
.venv/bin/python -B "$packet/replay.py" --full-usb
```

The portable mode of the expansion-history experiment uses the saved 20-cell and 320-cell local clock, comparison and terminal records. Running that script without `--portable` reconstructs the acquisitions from the USB formation. The remaining reduced-data scripts compare newly calculated values with saved results at their recorded precision. [Expansion-history scope and replay](expansion_history/README.md) · [Detector recount](recount_usb.py)
