# Level 202 electric release, radius 7,904

The AWS run settled 96,012,001 buffered owners. Its reporting core has 93,721,681 owners. The central observer acquired 91,149,110 distinct origin records through 7,904 consecutive productive journal versions. Version 7,905 first reaches the uncertified halo. The published selected journal therefore gives a certified prefix. The intact 7,904-step supplier route is included here. [Selected observer receipt](level202-central.json) · [Supplier route](level202-central-route.txt.gz) · [Measured runtime and memory](execution.json) · [Size registration](size-registration.json)

The material archive holds 48 cut-2 bytes per buffered owner, with 8 matching signed electric bytes. Primary outward changes and initial/settled charge are in thirds of e. A booked terminal exchange and return have their own recorded changes. The value −128 marks an unread field. Reciprocal strict seams in the whole buffer number 4,107,926, of which 2,051,497 carry a nonzero transfer. The 122,450,253 quiet seams leave the field fixed. Booked calibration replicas recorded 17,215,632 outward swaps across the buffer. The selected journal counts received sharp loads and versions. Its version number has a separate clock calibration. [Electrical receipt and fields](material/electric-summary.json) · [Owner and core geometry](material/geometry.json) · [Material readouts](material/summary.json) · [Eight-byte record schema](../../coupled/ELECTRIC_READERS.md)

The run registry gives the exact SHA-256 and byte count of every native file, selected observer product and run-scoped API index. The full central journal archive is **54,865,987 bytes**, SHA-256 **b6fc5d6a7d95bf1db0cae060f200861668378cdd8589829c50295981531f5bee**. An independent streaming decoder compared all 91,149,110 addresses, versions, ingress slots and loads with the packed producer records. When restricted through version 3,000, all 13,113,716 earlier origins reproduce the smaller registered journal's raw-record digest. [Independent complete journal and route check](selected-journal-verification.json) · [Run-scoped inventory](manifest.json) · [Download the full journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/level202-central-journal.npz) · [Download full native products using the registry](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/manifest.json) · [Observer API and coverage](../../cloud/reader.md)

The signed material detector independently counted 2,412,415 held signed trials among 16,915,901 terminal acquisitions in the reporting core. Formed idle equal-axis pairs gave corrected opposite readings on 394/765 X, 411/836 Y and 784/784 Z exposures. On the most sampled chart, 30, the corrected empirical rank lower bound was 5 at simultaneous 95% coverage across the two arms. The full per-setting counts preserve all 120 chart labels. [Conditional counts and joint bounds](signed-detector-summary.json) · [Download all count bins](signed-detector-counts.npz)

From the RER root, with the downloaded archive at the path supplied as the second argument, run the following checks. The earlier radius-3,000 receipt supplies an independent reference on the common causal domain.

```sh
python3 -m model.candidate_laws.reciprocal_seam.runs.verify_slice_journal \
  model/candidate_laws/reciprocal_seam/runs/level202-r7904/level202-central.json /path/to/level202-central-journal.npz \
  --earlier model/candidate_laws/reciprocal_seam/runs/level202-r3000/level202-central.json

python3 -m model.candidate_laws.reciprocal_seam.runs.read_selected \
  model/candidate_laws/reciprocal_seam/runs/level202-r7904/level202-central.json \
  --journal /path/to/level202-central-journal.npz --version 7904 --limit 5
```
