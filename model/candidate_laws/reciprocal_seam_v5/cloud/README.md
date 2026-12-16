# Replaying Reciprocal Seam v5

[Measured counts and manifest hashes](RESULTS.md) · [Run manifests](receipts/campaign.json) · [Simulation data](https://floatingpragma.ai/experiments/lss202-data.html?law=v5) · [Collider](https://ldc.floatingpragma.ai/v5/) · [Law](../SPEC.md)

The scientific release is `20261216-recorded-seam-v5`, campaign `20261216-v5-r13952-02`. It measures one ordered primary pass. Levels 1, 2, 3, 4, 8 and 10 are whole spheres. The large sample is the radius 13,952 cut of Level 202 with 96 extra rings. Observer 0 is the receiver at native key offset 1,597,151,118. Its first written home record is its local version zero.

## What each record can answer

**1 · Substrate.** Each owner sees three contacts, including abstentions. A strict pair differing by two loads produces two singles. An odd total has two minimizing placements. Both ends retain their incoming loads and a recorded bit selects a placement. The catalogue compares the two signed changes at every enrolled visit, checks their sum and follows each stock into its next recorded visit. A terminal pair can again differ by two. Read the terminal comparison separately from the decision during the visit.

**2a · Observer measurements.** The central three rings and the [full directory](https://ldc.floatingpragma.ai/v5/catalogue.html) expose both signed currents, incoming and outgoing loads and appointment references through the files. Charges use thirds of the declared charge unit. The zero-reference electric increment on a measured link is the squared current divided by 18. Abstentions have no meter reading. These are sharp detector copies at shot zero. A recorded stay can carry zero current and still have involved a random tie. A terminal booking is a separate measurement. Neither a held stock nor a footprint identifies a Standard Model particle or fixes a rest energy.

**2b · Agreement.** Each receiver can compare the first delivery of a named origin's home load with another receiver's report. Levels 1–4 include every receiver's first-receipt matrix, including missing origins in other components. Levels 8 and 10 record observer 0 to closure. The Level 202 run includes seven receiver histories, each with its own last exact version. Cut histories end before the first possible halo contribution. `journals/exchanges.json` lists the comparisons among these seven observers. A receiver's origin offsets and local versions are cumulative sums of `offset_delta` and `version_delta`. Decode `port_and_load` with quotient and remainder on division by four. Home journals report initial loads. They can be identical under different material rules. Use the contact directory or the per-owner visits to distinguish the rules. Local receipt versions and visit depths do not supply calibrated duration, spatial range or curvature.

## Provenance and controls

The four small inputs were rebuilt from the [registered preparations](../preparations.json). Larger runs reuse the checked wiring of the corresponding v4 preparation. Only the graph, slot and port arrays, and on Level 202 the key map, core mask and geometry certificates enter that reuse. The [inputs](receipts/inputs.json) bind their lengths and digests. The production worker generates fresh rows, visits, electric changes, journal records, groups and counts. Reference hashes of prior *home* journals are controls for unchanged enrollment. They do not determine the new material records.

The first allocation stopped after Level 4 when its prior private wiring was in archival storage. The second used verified copies of the 13 corresponding geometry files from the published preparation. All seven published runs were recomputed in the second allocation. No partial runs were spliced together. The [manifest validator](archive.py) checks a strict list of scientific paths, group sizes, receiver identities, measurement scopes and the cut boundary. [Publication](publish.py) verifies S3 checksums, including multipart copies, before promoting the campaign marker. The file SHA-256 and multipart S3 checksum are different fields.

## Local checks

From the research repository, with the Collider checkout alongside it, use Python 3.11 or later, NumPy, a C++ compiler and OpenSSL development headers. The local replay writes to a fresh temporary directory.

```sh
python -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5
python -m model.candidate_laws.reciprocal_seam_v5.cloud.report --check
work=$(mktemp -d)
python -m model.candidate_laws.reciprocal_seam_v5.cloud.pack "$work/program.tar.gz"
tar -xzf "$work/program.tar.gz" -C "$work"
python -B "$work/worker.py" --small
python -B ../large-defect-collider/science/reciprocal_seam_v5/verify_catalogue.py "$work/results"
```

To reproduce all seven runs locally, unpack into another fresh directory. Place only the listed files from each larger run's `material/` directory at `wiring/<run>/<filename>`. The exact list for each run is `preparation[run].wiring` in `inputs.json`. Run `python -B "$work/worker.py"` without flags. Use a machine sized for the large arrays and the seven concurrent journal readers. The production run used one r8gd.8xlarge worker with ephemeral storage. Compare decoded measurements, source digests and raw record hashes. Container-level ZIP metadata, machine information and S3 provenance can differ on local replay.

[Binary record layouts and the independent reader](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v5/CATALOGUE.md) · [Native implementation](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v5/primary.cpp) · [Browser and CLI](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v5/KERNEL.md)
