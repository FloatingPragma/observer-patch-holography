# OPH simulation archives

The archives pair observer records with the repair law, preparation,
schedule and verification for their simulation. Historical models and
prepared experiments carry their own source and readout.

| Repair law | Sphere and coverage | Observers | Available records | Access |
| --- | --- | ---: | --- | --- |
| Reciprocal Seam v3 | Levels 1–4, complete spheres | 80, 320, 1,280 and 5,120 | Every observer’s versioned journal through its local seal | [Repository data and readers](../../model/candidate_laws/reciprocal_seam/RUNS.md) |
| Reciprocal Seam v3 | Level 8, complete sphere preparation | 1 selected receiver on a 1,310,720-observer sphere | Observer 0’s complete history through seal 1,536 | [Closure receipt](../../model/candidate_laws/reciprocal_seam/runs/level8-observer0.json) · [Journal](../../model/candidate_laws/reciprocal_seam/runs/level8-observer0-journal.npz) |
| Reciprocal Seam v3 | Level 10, complete local sphere | 20,971,520 observers through the first two comparisons, one selected through closure | Observer 0 learned 20,916,302 remote readings and sealed at version 6,144 | [Whole-sphere prefix](../../model/candidate_laws/reciprocal_seam/runs/level10-all-observers-prefix.json) · [Closure receipt](../../model/candidate_laws/reciprocal_seam/runs/level10-observer0.json) · [Journal](../../model/candidate_laws/reciprocal_seam/runs/level10-observer0-journal.npz) |
| Reciprocal Seam v3 | Level 13, complete sphere | 1,342,177,280 | Enrollment census, first two journal comparisons and observer 0’s journal through seal | [Public API and downloads](#reciprocal-seam-v3-recordings) |
| Reciprocal Seam v3 | Level 202, certified central prefix | 1 receiving observer, 9,710,871 originating readings | All first arrivals through version 2,582 and one complete 2,582-link supplier chain | [Prefix and boundary receipt](../../model/candidate_laws/reciprocal_seam/runs/level202-central.json) · [Journal](../../model/candidate_laws/reciprocal_seam/runs/level202-central-journal.npz) |
| Reciprocal Seam v3 | Level 202, enlarged radius-3,000 slice with 96 buffer rings | 13,504,501 reporting observers, one complete central prefix | 13,113,716 distinct readings through version 3,000, with every earlier arrival reproduced | [Verified slice receipt](../../model/candidate_laws/reciprocal_seam/runs/level202-r3000/level202-central.json) · [Public measurements index](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/local-results.json) |
| Reciprocal Seam v3 | Level 15, bounded native patch | 8,326 embedded, 901 reporting | Central prefix through version 24 with independent halo and Level 10 ancestor controls | [Calibration and scope](../../model/candidate_laws/reciprocal_seam/refined_patch/README.md) · [Public patch manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level15-patch/manifest.json) |
| Reciprocal Seam v2 | Level 13, Complete sphere | 1,342,177,280 | Sealed enrollment, settled gateway receipts and calibrated terminal comparisons at cuts 0–2 | [Public API and downloads](#joined-law) |
| Reciprocal Seam v2 | Level 202, Large Slice Simulator | 10,003,960 | Sealed enrollment, settled gateway receipts and calibrated terminal comparisons at cuts 0–2 | [Public API and downloads](#joined-law) |
| Interval Echo, strict sharp repair | Level 13, whole sphere | 1,342,177,280 | Complete histories through settlement at round 96 | [Public query and download](#interval-echo-strict-repair-on-level-13) |
| Interval Echo, strict sharp repair | Level 202, LSS slice | 10,003,960 | Per-observer histories through round 1,000. Last repair at round 81. | [Private S3](#interval-echo-strict-repair-on-level-202) |
| Interval Echo, streamed run | Level 11, whole sphere | 83,886,080 | Aggregate census over 12,287 services | [Private S3](#interval-echo-level-11-streamed-census) |
| Mamenas–Visser, native formation | Level 202, LSS slice | 79,268,446 | Per-observer comparison and detector records for 48 booked sweeps | [Private S3](#48-sweep-archive-location) |
| Mamenas–Visser, native formation | Level 202, LSS slice | 10,003,960 | Per-observer comparison and detector records for 1,000 booked sweeps | [Private S3](#1000-sweep-archive) |
| Mamenas–Visser, native formation | Levels 0, 1, 2, 6, 12 and 13, whole spheres | Up to 1,342,177,280 | Formation records at the registered cuts | [Private S3](#mamenasvisser-full-sphere-formation) |

The Large Slice Simulator (LSS) archives report a core cut of the level-202
sphere. Observer counts in the table refer to the recorded core for a slice
and the entire sphere for a whole-sphere run. Private S3 requires authorized
AWS credentials.

<!-- reciprocal-seam-v3-recordings:start -->
<a id="reciprocal-seam-v3-recordings"></a>

## Reciprocal Seam · archived individual observer recordings

Each journal in the `20261201-versioned-v3` archive identifies the originating observer, its first measured sharp reading, the supplying native gateway and the first local version at which the receiving observer acquired that reading. The terminal material detector and its booked clock exposure are separate records. Slice histories end before the first reachable reporting halo. [Anonymous downloads and SHA-256 catalogue](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/catalogue.json) · [Atlas files](https://floatingpragma.ai/experiments/lss202-files.html#reciprocal-seam-v3) · [Four named-observer experiments and next tests](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/tests/manifest.json) · [Observed excitations and their defect candidates](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/interpretation/observed-excitations.html) · [Photon, Higgs and electron searches](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/interpretation/particle-search.html)

The electric cut replay takes its geometry, bookings and preparation addresses from the archive and computes new comparisons with the current charge–flux rule. Its two closed cuts agree on the selected whole-unit passage using booked swaps and the declared exterior reference charges. [Replay and scope](../../model/candidate_laws/reciprocal_seam/openwave/row_01/closed_cut/NATIVE_READOUT.md)

The read-only API returns the registered coverage per run. For a receiving observer at Level 2 it returns that observer’s journal entries at a specified local version. The Level 10 and Level 202 examples query published large-sphere or slice records. [API catalogue](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3) · [Observer 13 at local version 3](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level2/observers/13/journal/3) · [Level 10 final productive arrival](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level10/journal/6143) · [One central reading at Level 202 version 3,000](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000/journal/3000?limit=1)

| Dataset | Recording coverage | Download |
|---|---|---|
| Levels 1–4 | Native material and all individual journals to seal on spheres of 80, 320, 1,280 and 5,120 observers | [Complete-sphere archive manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/supplementary/manifest.json) |
| Level 8 | One complete journal on 1,310,720 observers. Observer 0 sealed at version 1,536 | [Journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/supplementary/level8/level8-observer0-journal.npz) |
| Level 10 | All 20,971,520 material rows and first two journal comparisons across active observers. Observer 0 sealed at version 6,144 | [First two comparisons](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level10/level10-all-observers-prefix.json) · [Selected journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level10/level10-observer0-journal.npz) |
| Level 13 | 1,342,177,280 native observers. Observer 0 acquired 1,338,637,098 distinct origins and sealed at local version 49,152. The archive also gives the enrollment census and first two comparisons across active observers. Third observers recorded the lower weak component in 1,230,456 of 2,459,943 corrected Z measurements at booked material encounters. An electron assignment also requires charge, physical spin and rest energy for the same excitation. | [Sphere manifest and checksums](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level13/manifest.json) · [Observer 0 journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level13/level13-observer0-journal.npz) · [Query its final productive version](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level13/journal/49151?limit=1) · [Whole-sphere weak-component census](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/tests/particle-search/level13-material-search.json) · [Exhaustive comparison with the archived material rows](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level13-material-identity.json) · [Material frames and checksums](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/manifest.json) |
| Level 15 native patch | 901 reporting observers in a buffered 8,326-observer patch. Selected prefix through version 24, checked with a second buffer | [Native material, journal and route](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level15-patch/manifest.json) |
| Level 202 slices | At core radius 2,582 the central observer recorded 9,710,871 origins. Enlarging the core to radius 3,000 reproduced them exactly and extended the same history to 13,113,716 origins | [Original journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/supplementary/level202-r2582/level202-central-journal.npz) · [Enlarged journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level202-r3000/level202-central-journal.npz) · [Independent cloud replay](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/supplementary/level202-r3000/independent-cloud-replay.json) |
<!-- reciprocal-seam-v3-recordings:end -->

## joined law

### Reciprocal Seam v2 · Public coupled observer records

One echosahedron owns each record. At cut 0 it seals its load preparation, local enrollment and priority word. At cut 1 the mutually enrolled gateways settle their strict or quiet outcomes, and each strict double–vacancy encounter writes a weak singlet across two observers. At cut 2 one exclusive appointment per eligible sibling family can carry an original stock across a native gateway and back.

The readout compares a bare return with an inverse-chart return on fresh matched preparations. A prepared five-level stock is compared with its original held reference. Each newly formed weak pair is compared on its actual two endpoints. The clock measurements use separate port-zero observations in two launch phases of the native spatial hand. The three cuts order receipts. Elapsed local exposure and clock clicks appear in the terminal record.

The gauge test uses 157 calibrated pulse settings, including both signs of twelve port generators and both orders of 66 pairs. Observers read 24 code analyzers. Matrix rank inferred from the records applies to this prepared response. Exhaustion of every possible observer comparison, physical electric charge, physical spin, the global gauge quotient and particle identity require additional measurements.

<!-- reciprocal-seam-v2-analysis:start -->
The research findings compare the measurements on the two carriers. The defect catalogue records the support and controls for the collar, weak-stock and closed-chart comparisons. [Research findings](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/analysis/FINDINGS.md) · [Defect and excitation catalogue](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/analysis/DEFECT_CATALOGUE.md) · [Analysis inventory](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/analysis/index.json) · [Reproduce the analysis](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/analysis/replay.zip) · [Regenerate the acquisition table](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/analysis/worker-source-addendum.zip).
<!-- reciprocal-seam-v2-analysis:end -->

| Carrier | Reporting observers | Acquired terminal comparisons | Formed stocks with original partner | Data shards | Compressed shard bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 13 · Complete sphere | 1,342,177,280 | 242,209,227 (18.05%) | 16,390,532 | 1,280 | 39,925,742,396 |
| Level 202 · Large Slice Simulator | 10,003,960 | 1,806,422 (18.06%) | 122,262 | 10 | 297,419,399 |

**Level 13 · Complete sphere.** 1,342,177,280 reporting observers across the complete sphere. 34,524,431 signed reference exposures resolved at least 12 of the twelve candidate directions under the simultaneous 95% sampling bound. [Observer API](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v2/level13) · [Example at cut 2](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v2/level13/rows/0?round=2) · [Manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/manifest.json) · [Full receipt audit](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/audit.json) · [Measured response](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/measured-current.json) · [All files](https://floatingpragma.ai/experiments/lss202-files.html#joined-law-level13).

**Level 202 · Large Slice Simulator.** 10,003,960 reporting observers in the radius-2,582 core. 757,584 additional observers in 96 surrounding rings protect its local comparisons. 256,496 signed reference exposures resolved at least 1 of the twelve candidate directions under the simultaneous 95% sampling bound. [Observer API](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v2/level202) · [Example at cut 2](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v2/level202/rows/0?round=2) · [Manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level202/manifest.json) · [Full receipt audit](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level202/audit.json) · [Measured response](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level202/measured-current.json) · [All files](https://floatingpragma.ai/experiments/lss202-files.html#joined-law-level202).

Use the v2 API path `/{run}/rows/{ordinal}?round={cut}` for a zero-based reporting row or `/{run}/observers/{native_decimal_address}?round={cut}` for an echosahedron. Omit the cut for the final comparison. Both runs expose cuts 0, 1 and 2. The manifests carry the SHA-256 of each indexed shard. [Source archive](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/source.tar.gz) · [Verified downloader](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/mirror.py).

### Retired Reciprocal Seam v1

The older sharp-stock release followed six prescribed transfers through cut 14. The v2 manifests above replace its sphere and slice downloads.

## Interval Echo

### Interval Echo strict repair on level 13

This is the largest completed Interval Echo run in the archive. Anyone can
query an individual observer or download the packed archive over HTTPS.

| Field | Run specification |
| --- | --- |
| Carrier | Complete level-13 sphere with 1,342,177,280 observers. |
| Preparation | Fair zero-or-two initial loads with SplitMix64 seed 20261126. |
| Repair | A priority-eligible extreme pair accepts a quarter-probability offer. A successful write records the signed comparison and changes both endpoint loads to one. |
| Observer records | Initial loads, signed repairs by service round, reciprocal neighbor IDs and gateway ports. Each archived row decodes to 48 bytes. |
| Settlement | 6,018,296,558 accepted strict repairs. The final write is in round 96. The independent terminal scan finds zero eligible seams, agrees on reciprocal records and verifies conserved total load 16,106,049,786. |
| Archive | 1,280 indexed record shards with 32,051,511,530 encoded bytes. The complete S3 mirror has 1,309 objects and 32,053,150,875 bytes, including readers, source, receipts and analyses. |

The USB file inventory matches the S3 mirror path for path and byte count
for byte count. The manifest SHA-256 is
`3c0b240ac4464afd9b82251b46a86c6622a87a8a281d0ad159b641413360f824`.
Round labels count strict-service rounds in the simulation. The reader
reconstructs each observer’s history from its archived load and write records.
[Archive guide](https://dovybzrnzxfo1.cloudfront.net/README.md) ·
[Manifest](https://dovybzrnzxfo1.cloudfront.net/manifest.json)

#### Query one observer over HTTPS

Use Python 3.11 or later. The reader uses two shard ranges after loading
the manifest. Observer IDs range from 0 to 1,342,177,279. Query any round from
0 to 96, or omit `--round` for the settled readings.

```sh
STRICT=https://dovybzrnzxfo1.cloudfront.net
curl -fsS "$STRICT/observer.py" -o observer.py
python3 observer.py "$STRICT" 0 --round 5
python3 observer.py "$STRICT" 0
```

#### Download a verified copy

Allow about 33 GB of free disk space. The downloader verifies the size and
SHA-256 of every file against the manifest. Use the same reader on the local
directory after download.

```sh
STRICT=https://dovybzrnzxfo1.cloudfront.net
curl -fsS "$STRICT/mirror.py" -o mirror.py
python3 mirror.py "$STRICT" ./interval-echo-level13
python3 ./interval-echo-level13/observer.py ./interval-echo-level13 0 --round 5
```

The authenticated S3 prefix is
`s3://oph-model-sim-universe-20261123/strict/level13-seed20261126-v1/`.
[Open the S3 prefix](https://s3.console.aws.amazon.com/s3/buckets/oph-model-sim-universe-20261123?region=us-east-1&prefix=strict%2Flevel13-seed20261126-v1%2F)

### Interval Echo strict repair on level 202

On the certified level-202 LSS carrier, the strict Interval Echo service
records 44,826,134 writes in or incident to the 10,003,960 owners of the
radius-2,582 core. The last write occurs at round 81, and the terminal scan
finds zero ready seams.
The archived records recover every cut through round 1,000. The authorized
S3 range reader reproduces all 1,001 center cuts and the two shared center
gateway repairs. [Exact reduction and query](../../model/experiments/interval_echo_consensus/lss202/README.md) ·
[Run receipt](../../model/experiments/interval_echo_consensus/lss202/results.json) ·
[Atlas access card](https://floatingpragma.ai/experiments/lss202-data.html#interval-echo-1000)

#### Query and download the LSS slice

Use an authorized AWS profile in `us-east-1` and the Interval Echo reader
from the RER checkout with NumPy, SciPy and `boto3`. The example reads the
center by default. Pass `--owner` with a full decimal address to select
another owner.

```sh
export AWS_DEFAULT_REGION=us-east-1
IE1000=s3://oph-lss202-484819296236-us-east-1/runs/20261130-interval-echo-10m-1000sweep-e4d9a8
aws s3 cp "$IE1000/complete.json" -
python3 -m model.experiments.interval_echo_consensus.lss202 query \
  "$IE1000/full.records.npz" --sweep 1 --sweep 81 --sweep 1000
```

For a local copy of the roughly 600 MB records and matching topology, verify
the downloaded files against the included SHA-256 inventory.

```sh
mkdir -p interval-echo-lss202
for name in full.records.npz full.topology.npz full.run.json center.records.json archive.sha256; do
  aws s3 cp "$IE1000/$name" "interval-echo-lss202/$name"
done
(cd interval-echo-lss202 && sha256sum --check archive.sha256)
```

### Interval Echo level 11 streamed census

This run streamed 83,886,080 observers over 12,287 services and counted
41,546,609,926 transfers. The archive supplies aggregate JSON for the
whole sphere.

```sh
IE11=s3://oph-lss202-484819296236-us-east-1/runs/interval-echo-workspace-20261130/interval-echo-gpu-census-l11
aws --region us-east-1 s3 cp "$IE11/census.json" ./census.json
aws --region us-east-1 s3 cp "$IE11/manifest.json" ./manifest.json
```

### Interval Echo prepared-guide recoil

The prepared ring-guide comparison tests dressed negative charges at widths
15, 21, 31, 45 and 63. It covers 64 combinations of ring width, dressing and
contrast and four held momentum appointments per setting. The retained
intervals report recoil, line selection probabilities and phase draws. The
corrected review uses all 64 cases. The raw execution has 60 complete cases
and four checkpoint or error records. Data apply to these prepared bands and
their clock and selection apparatus.

```sh
RECOIL=s3://oph-lss202-484819296236-us-east-1/runs/20261130-dressed-recoil-ZYIBvx
aws --region us-east-1 s3 cp "$RECOIL/review.json" -
aws --region us-east-1 s3 cp "$RECOIL/records.tar.gz" .
aws --region us-east-1 s3 cp "$RECOIL/recovered-records.tar.gz" .
```

The two record bundles total 965,559 bytes. `review.json` supplies their
SHA-256 digests and the distinction between the raw and recovered records.
[Open the S3 prefix](https://s3.console.aws.amazon.com/s3/buckets/oph-lss202-484819296236-us-east-1?region=us-east-1&prefix=runs%2F20261130-dressed-recoil-ZYIBvx%2F)

### Interval Echo retained histories and surveys

The workspace collection contains eight groups. Each group has a
`manifest.json` with its source, archive fields and SHA-256 digests.
The records retain their original preparation and controller service counts.

| Group | Simulation card |
| --- | --- |
| `interval-echo-observers-l2` | 320 cells, 128 services. |
| `interval-echo-observers-l6` | 81,920 cells, 480 services. |
| `interval-echo-observers-l8` | 1,310,720 cells, 512 services. |
| `interval-echo-stream-inputs-l4`, `-l6`, `-l9` | Sphere maps at levels 4, 6 and 9. Levels 4 and 6 also have service schedules. |
| `interval-echo-openwave-plotted-observations` | Four exports with prepared contact, connected-pair and transport readings used for plots. |
| `interval-echo-gpu-census-l11` | [Level-11 streamed census](#interval-echo-level-11-streamed-census). |

The three full-history groups use seed 20261121 and record signed tags,
positive primary readings, mobile doubles and a five-position hand. Each
`universe.json` records the executable source hashes and modified-checkout
status.

```sh
IE=s3://oph-lss202-484819296236-us-east-1/runs/interval-echo-workspace-20261130
aws --region us-east-1 s3 cp "$IE/catalog.json" -
aws --region us-east-1 s3 cp "$IE/interval-echo-observers-l2/universe.json" -
aws --region us-east-1 s3 cp "$IE/interval-echo-observers-l2/universe.npz" .
python3 -c 'import numpy as np; print(np.load("universe.npz", allow_pickle=False).files)'
```

The strict-survey ZIPs retain their own source and instrument receipts. The
level-12 clock survey covers 21 observer sites and 63 links. The level-202
observer survey contains a 21-station clock comparison and 274 beacons. The
level-202 cosmology packet contains a sparse echo census and a conditional
galaxy-clock calculation. The level-202 results are scoped reconstructions.
None establishes a complete settled level-202 history.

```sh
SURVEYS=s3://oph-model-sim-universe-20261123/local-replays
aws --region us-east-1 s3 cp "$SURVEYS/level12-seed20261126/clock-survey-v1.zip" .
aws --region us-east-1 s3 cp "$SURVEYS/level202-seed20261126/observer-survey-v1.zip" .
aws --region us-east-1 s3 cp "$SURVEYS/level202-seed20261126/cosmology-predictions-v1.zip" .
```

## Mamenas–Visser

The Mamenas–Visser Large Slice Simulator archives eight-shot comparison banks
and both observer stations’ polarization clicks from each booked sweep, along
with each reported owner's initial sector word. The runs use cuts of the same
level-202 sphere. Each cut includes one extra gateway ring per sweep to cover
all influences on the reported core under the registered schedule.
[Experiment and record format](../../model/experiments/mamenas_visser_formation/LSS202.md)

The [cut audit](../../model/experiments/mamenas_visser_formation/lss202_geometry/AUDIT.md)
verifies the recorded geometry and the boundary argument. It also gives an
exact symmetry outside the archive where equally scoring gateway ports yield
different material-clock readings.

### 48-sweep archive location

The main run used native Mamenas–Visser formation. Its initial level-202
cut contains 80,318,710 cells including the halo. The archive reports all 48
booked sweeps for the 79,268,446 owners of the core.

The data are in private S3 storage in `us-east-1`. Use an AWS profile with
read access to the objects. Listing the prefix also requires bucket listing
permission. [S3 object access](https://docs.aws.amazon.com/AmazonS3/latest/API/API_GetObject.html)

```sh
PREFIX=s3://oph-lss202-484819296236-us-east-1/runs/20261130-48sweep-iqYe4d-linear
REGION=us-east-1
aws --region "$REGION" s3 ls "$PREFIX/"
aws --region "$REGION" s3 cp "$PREFIX/complete.json" -
```

| Stage | Core radius | Reported owners | Initial owners including halo | Record archive |
| --- | ---: | ---: | ---: | --- |
| Pilot | 258 | 100,234 | 140,914 | `pilot.records.npz` |
| Calibration | 816 | 1,000,009 | 1,121,041 | `calibration.records.npz` |
| Backup | 2,582 | 10,003,960 | 10,379,296 | `backup.records.npz` (18,307,262,148 bytes) |
| Main | 7,269 | 79,268,446 | 80,318,710 | `full.records.npz` (145,061,272,372 bytes) |

The main run starts at halo radius 7,317 and computes 120,662,773,308
eight-shot comparison banks, counting each gateway booking once. Evolution
takes 240.65 seconds on 192 workers. The observed overlap agrees with the
retained reference on 409 initial sector words, 647,856 endpoint bank bytes,
and 471,168 detector bits in the shared core over all 48 sweeps.
[Run receipt](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_run.json) ·
[Archived comparison](../../model/candidate_laws/mamenas_visser/openwave/row_11/long_slice/README.md)

The `artifact` field of `complete.json` identifies `full.records.npz`. Each
stage has a matching `.run.json` with the observation counts and array
digests, a `.topology.npz` with the certified gateway geometry, and a
`.geometry.json` with its topology receipt.

The retained startup prefix `runs/20261130-48sweep-iqYe4d/` contains a
completed 100,234-cell pilot. The parallel prefix
`runs/20261130-48sweep-iqYe4d-parallel/` adds a completed 1,000,009-cell
calibration. Both prefixes use the same bucket and region as the linear
archive. The four observation-array hashes match the corresponding linear
stages. Use each prefix's own topology alongside its records. The two
startup prefixes end at those stages.

#### Query without downloading the archive

From the RER checkout, use the record reader with NumPy, `boto3`, and your
authorized AWS profile. The example reads the reference owner’s first and
last booked sweeps. The reader fetches only the necessary S3 byte ranges and
pins the object’s ETag across requests. This query transferred 245,458 bytes
from the 145 GB main archive and reproduced the archived words for both
sweeps. [Query reader and examples](../../model/experiments/mamenas_visser_formation/lss202_records/README.md)

```sh
STAGE=full
REF=model/candidate_laws/mamenas_visser/openwave/row_11/long_slice
OWNER=$(jq -r '.level202.center' "$REF/audit.json")
QUERY=model.experiments.mamenas_visser_formation.lss202_records
AWS_DEFAULT_REGION="$REGION" python3 -m "$QUERY" \
  "$PREFIX/$STAGE.records.npz" --owner "$OWNER" --sweep 1 --sweep 48
```

Use the full decimal owner address. Sweep numbers start at 1. The query returns
both original click words, their coincident ports, the comparison bytes, and
the run digests. Omit `--owner` and `--sweep` to read only metadata.

#### Download or scan a full slice

Read the small run receipt first to check the archive size. For a broad scan
with limited local disk, run the download on temporary compute in `us-east-1`
with enough attached storage. Map the stored arrays read-only with
`RecordArchive.map_array`, process them in owner blocks, and keep the derived
measurements. The memory map uses the archive file directly. Both access paths
use the durable S3 copy independently of the simulation instance.
[AWS download command](https://docs.aws.amazon.com/cli/latest/reference/s3/cp.html) ·
[Read-only scan example](../../model/experiments/mamenas_visser_formation/lss202_records/README.md)

```sh
aws --region "$REGION" s3 cp "$PREFIX/$STAGE.run.json" -
aws --region "$REGION" s3 cp "$PREFIX/$STAGE.records.npz" "./$STAGE.records.npz"
aws --region "$REGION" s3 cp "$PREFIX/$STAGE.topology.npz" "./$STAGE.topology.npz"
```

### 1,000-sweep archive

#### Simulation card

| Field | Run specification |
| --- | --- |
| Carrier | Certified cut of the level-202 OPH sphere. Radius is distance in gateway hops from the center address in `full.run.json`. |
| Reporting core | 10,003,960 cells through radius 2,582. |
| Initial cut | 19,251,460 cells through radius 3,582, including a 1,000-ring halo around the core. |
| Law and preparation | Native Mamenas–Visser, with independently sampled initial sector bits and aligned stocks within those sectors. The registered formation protocol and address-keyed draw scheme `oph/mamenas-visser/aligned-eight-shot/v1` make the preparation and subsequent draws reproducible. |
| Repair schedule | 1,000 booked sweeps. Each sweep serves 30 internal seams per active cell, reversing the internal order on alternating sweeps, then serves the gateways on distinct ports and reads both observer stations. |
| Observer records | Each reported cell has its address and initial sector word. Each sweep supplies 30 internal and three gateway eight-shot sign banks and two 12-bit polarization click words. |
| Execution | 192 workers on an AWS `r9gd.48xlarge`. Evolution took 839.08 seconds and evaluated 453,036,584,250 comparison banks, counting a shared gateway bank once. |
| Storage | The range-readable `full.records.npz` is 370,686,901,536 bytes. `full.topology.npz` stores the certified geometry. |

The halo covers the dependency cone of every reported record through the
cutoff. This gives agreement with a full-sphere continuation that shares the
preparation, port labels, frames, bookings and draws in those cones. The sweep
index orders bookings. The central clock readout uses native reference visits.
Establishing settlement requires a shared readout of a completed history and
the applicable consensus theorem premises.
[LSS schedule and dependency bound](../../model/experiments/mamenas_visser_formation/LSS202.md#parallel-execution) ·
[Mamenas–Visser specification](../../model/candidate_laws/mamenas_visser/SPEC.md)

#### Access the records

Use an AWS profile with read access to the private S3 objects in `us-east-1`.
`complete.json` lists the verified objects, byte sizes and S3 checksums.
The central observer’s 1,000-sweep history (822 kB) and decoded clock (21 kB)
are available as individual downloads. [S3 object access](https://docs.aws.amazon.com/AmazonS3/latest/API/API_GetObject.html)

```sh
RUN1000=s3://oph-lss202-484819296236-us-east-1/runs/20261130-c091c67393-visser-10m-1000sweep
export AWS_DEFAULT_REGION=us-east-1
aws s3 cp "$RUN1000/complete.json" -
aws s3 cp "$RUN1000/center.records.json" ./center.records.json
aws s3 cp "$RUN1000/center.clock.json" ./center.clock.json
```

For any recorded cell, run the range reader from a RER checkout with NumPy
and `boto3` installed. This example uses `jq` to read the full decimal center
address from the run receipt. Pass another address to `--owner` to read that
cell. [Range reader](../../model/experiments/mamenas_visser_formation/lss202_records/README.md)

```sh
OWNER=$(aws s3 cp "$RUN1000/full.run.json" - | jq -r '.center')
python3 -m model.experiments.mamenas_visser_formation.lss202_records \
  "$RUN1000/full.records.npz" --owner "$OWNER" --sweep 100 --sweep 500 --sweep 1000
```

#### Verification and replay

The first 48 sweeps match the independent reference on 409 initial words,
647,856 endpoint bank bytes and 39,264 detector words. The S3 range check
matched the central records at sweeps 1, 48, 100, 500 and 1,000 in 413,306
bytes. Its output is in `center.range-check.json`.

The two endpoint records match for all 3,000 gateway banks at the center.
Replaying the center’s instrument with its bank records, preparation word
and registered draws reproduces all 24,000 detector bits. `center.clock.json`
gives 357.245, 1,811.782 and 3,599.939 cumulative reference visits at sweeps
100, 500 and 1,000. At those sweeps, 30, 30 and 32 of the center’s 33 banks
contain at least one negative sign. All 1,000 center sweeps match the
independent replay.
[Clock decoder](../../model/experiments/mamenas_visser_formation/center_clock.py)

The run receipt identifies the exact source bundle, registered protocol and
output fingerprints. `archive.sha256` carries the file hashes for validating
local copies. To scan the full archive on temporary compute in `us-east-1`,
use the [download and memory-mapping commands](#download-or-scan-a-full-slice)
with `PREFIX="$RUN1000"`, `REGION=us-east-1` and `STAGE=full`.
[Run receipt](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_1000_sweep_run.json)

### Mamenas–Visser full-sphere formation

| Field | Run specification |
| --- | --- |
| Carrier | Complete spheres at subdivision levels 0, 1, 2, 6, 12 and 13, with 20, 80, 320, 81,920, 335,544,320 and 1,342,177,280 cells respectively. |
| Preparation | Independent fair sector bits with a common aligned polarization. The counter-based generator uses seed `2026112900 + level`. |
| Native schedule | An initial matching commits sectors. Each of two 30-seam internal passes is followed by four bookings per external seam, with detector reads after visits one and four. The second internal pass reverses the order. The primary comparison banks use one shot. |
| Records | The five fixed-width files per level hold gateway labels, the initial sector word, signed comparisons and both observers’ polarization clicks at the registered cuts. They use 25 bytes per cell in all. |
| Controls | Levels 0 and 2 also retain sixteen-sweep eight-shot replays, including pinching and randomized-polarization controls. |
| Archive | 91 files, totaling 41,985,370,684 bytes, including the SHA-256 manifest, standalone Python reader, source bundle, census and geometry receipts. |

The level-13 run uses geometric addresses and adjacency from the strict
sphere archive. Mamenas–Visser generates its own preparation and observer
records on that carrier. At level 13 the two readers recovered all 96
protected sector shapes. For the all-zero source at cell 31,807, both
observers record a click at interior port 3 after boundary service and the
second internal pass. The paired replay
holding the active external rotation at the identity gives two zero readings.
This establishes the boundary-induced click for that preparation and matched
intervention. The receipts identify the schedule and the shared comparison
behind the inference. [Formation experiment](../../model/experiments/mamenas_visser_formation/README.md)

The archive uses private S3 in `us-east-1`. The example downloads the reader,
its protocol and the five level-6 record files, then decodes one cell. These
record files total 2,048,000 bytes. The same reader accepts each supported
level from files downloaded at that level.

```sh
FORMATION=s3://oph-lss202-484819296236-us-east-1/runs/mamenas-visser-formation-20261129
export AWS_DEFAULT_REGION=us-east-1
aws s3 cp "$FORMATION/manifest.json" -
mkdir -p mv-formation
for name in reader.py protocol.json L6.gates L6.internal L6.external L6.internal2 L6.external2; do
  aws s3 cp "$FORMATION/$name" "mv-formation/$name"
done
python3 mv-formation/reader.py mv-formation 6 31807
```

Use `aws s3 sync "$FORMATION/" mv-formation/` for a complete mirror. The
standalone command `python3 mv-formation/reader.py mv-formation --verify`
validates that copy against the native manifest. For a single field on level
13, request a byte range from the corresponding object. The second internal
record occupies seven bytes, starting at `7 * cell`, in
`L13.internal2`. The archive README specifies all five strides and layouts.

```sh
cell=31807
start=$((7 * cell))
aws --region us-east-1 s3api get-object \
  --bucket oph-lss202-484819296236-us-east-1 \
  --key runs/mamenas-visser-formation-20261129/L13.internal2 \
  --range "bytes=$start-$((start + 6))" cell-31807.internal2
```

The source ZIP and all 90 file digests were verified when building the
per-file mirror. `mirror-verification.json` records this check. The original
34.6 GB compressed bundle and its SHA-256 sidecar are in
`s3://oph-model-sim-universe-20261123/mamenas-visser/formation/`.

### Mamenas–Visser research packets

Fifteen USB ZIPs contain prepared replays, measured observer comparisons,
controls and source packages for family discrimination, mass and gravity,
metrology and electron criteria. These are research packets for the
preparations and instruments named in their own receipts. Consult the
per-file scope in `catalog.json` before drawing a cross-run inference.

```sh
PACKETS=s3://oph-lss202-484819296236-us-east-1/runs/mamenas-visser-usb-research-20261129
aws --region us-east-1 s3 cp "$PACKETS/catalog.json" -
aws --region us-east-1 s3 ls "$PACKETS/"
```

### Analyses using the archive

The full sector census finds isolated single-mark sources and reconstructs
closed inter-owner routes on the certified carrier. The charged continuation
uses independently calibrated clocks and a joint work read. The photon
search uses selected archived loops with a supplied moving reference. Its
small deposited fragments support local replay. [Sector census and route
audit](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/sector_scan/README.md) ·
[Charged continuation](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/README.md) ·
[Retained phase on archived routes](../../model/candidate_laws/mamenas_visser/openwave/row_29/moving_reference/README.md)

### What a collision record would require

The formation pass keeps initial sector labels fixed. It compares overlapping
stocks and records both stations’ polarization clicks after each booked
sweep. Those histories can nominate active contact windows and junctions.
An effective collision record needs two independently identified arrivals,
an interaction, and correlated outgoing readings joined by the observers on
their calibrated local clocks. The sweep index orders bookings on the
simulator. Connecting it to either observer's advancing clock requires a
clock calibration. [Formation kernel](../../model/experiments/mamenas_visser_formation/lss202_cpu/kernel.cpp)

A prepared collider can use a certified junction with two retained incoming
routes. Each arm verifies the incident charge and direction before the
common contact. Downstream stations compare outgoing charge, energy and
momentum and the controller's work on that event. Single-arm, delayed-arrival
and ordinary-exchange controls distinguish scattering from coincidences and
detector effects. The declared Mamenas–Visser particle–hole experiment gives
a positive control for opposite-defect removal and same-product energy
export. [Matched exterior read](../../model/candidate_laws/mamenas_visser/openwave/row_08/matched_clock_wire/README.md)

## CCF prototype simulations

The CCF collection has its own model and apparatus. CCF-1 retains the
998,562-cell Metropolis execution and its transition continuation, the
100,002-cell pilot and its continuation, and the carrier files. Its saved
frames check particle counts and seam fluxes against the integer Gauss
constraint. The schedule and temperature are simulation inputs.
CCF-2 retains a 170-cell, 400-sweep local-capacity pilot and the prepared
charged-parent contact readings. Keep each prototype’s source and controls
attached to its records.

```sh
CCF=s3://oph-lss202-484819296236-us-east-1/runs/ccf-workspace-20261130
aws --region us-east-1 s3 cp "$CCF/catalog.json" -
aws --region us-east-1 s3 cp "$CCF/ccf1-million/manifest.json" -
```

## Historical OPH simulation archives

These archives retain the model, preparation and instruments named in their
own receipts. The historical Law C integer and mean-repair ensembles and the
mixed experiment snapshots have separate provenance from Interval Echo and
Mamenas–Visser.

| Archive | Simulation card | Access and verification |
| --- | --- | --- |
| Law C particle and clock runs, levels 3–7 | Five whole-sphere seeded integer-balancing runs with recorded attempts, transferred load, consistent cuts, observer readouts and a declared Z6 tracking register. The tarballs total 1,950,919,788 bytes. | `s3://oph-particles-data-20261111/`. `DATASET.md` defines the schema, `runs/SHA256SUMS` lists the tarball hashes, and the schema names `oph_defects/dataset.py` as the run reader. |
| Settled tower, levels 8–10 | Integer-repair ensembles and separate mean-repair controls, together with manifold, refinement and spectral analyses. The level-10 verification receipt covers 20,971,520 cells and 31,457,280 gateways and checks the 88-sweep integer run for seed 919100 and its 64-sweep mean control. | `s3://oph-settled-tower-20260924/`. The inventory has 633 objects and 20,118,894,096 bytes. Begin with `runs/L10/verify_0.json`, the level-specific receipts and `geo/`. |
| GPU working archive | A snapshot with closed-loop, exact-federation level-5, time-series, twist, universe and viewer experiments. Per-run summaries and source pins identify the model and readouts for each experiment. | `s3://oph-universe-runs-20261110/gpu-box/`. The inventory has 1,692 objects and 32,507,988,199 bytes. `ARCHIVE_SHA256_gpu-box.txt` lists the archived outputs and their hashes. |
| Compact `oph-physics-sim` archive | A 3,656-file working archive with universe levels 3–7, closed-loop, Law C, Z6, icosahedral and E6 campaigns. The experiment directories identify the recorded quantities and source for each campaign. | The 2,657,400,036-byte object is `s3://cadence-advantage-20260928-09c6e2/local-archive-20261118/oph-physics-sim-runs-20261118.tar.zst`. The SHA-256 and extraction command are below. |

Use an AWS profile with object read access in `us-east-1`. The commands
below read the small receipts before any bulk download.

```sh
export AWS_DEFAULT_REGION=us-east-1
aws s3 cp s3://oph-particles-data-20261111/DATASET.md -
aws s3 cp s3://oph-particles-data-20261111/runs/SHA256SUMS -
aws s3 cp s3://oph-settled-tower-20260924/runs/L10/verify_0.json -
aws s3 cp s3://oph-universe-runs-20261110/gpu-box/ARCHIVE_SHA256_gpu-box.txt -
```

To retrieve the compact archive, verify the full object before extraction.

```sh
FILE=oph-physics-sim-runs-20261118.tar.zst
aws --region us-east-1 s3 cp "s3://cadence-advantage-20260928-09c6e2/local-archive-20261118/$FILE" "$FILE"
printf '%s  %s\n' 273af296ca9882a5ed4f65965db31aae0dd2fdd26585caae429291b679b9a9bc "$FILE" | sha256sum --check
tar --zstd -xf "$FILE"
```
