# Level-202 formation observer data

The Mamenas–Visser Large Slice Simulator records an initial sector word,
eight-shot comparison banks, and both observer stations’ polarization clicks
at each reported owner. The archived instrument uses 48 booked sweeps on one
level-202 slice. Each sweep ends with a reading at both stations. The initial
execution includes 48 extra gateway rings to cover influences on the recorded
core. [Experiment and record format](../../model/experiments/mamenas_visser_formation/LSS202.md)

## Archive location

The data are in private S3 storage in `us-east-1`. Use an AWS profile with
read access to the objects. Listing the prefix also requires bucket listing
permission. [S3 object access](https://docs.aws.amazon.com/AmazonS3/latest/API/API_GetObject.html)

```sh
PREFIX=s3://oph-lss202-484819296236-us-east-1/runs/20261130-48sweep-iqYe4d-linear
REGION=us-east-1
aws --region "$REGION" s3 ls "$PREFIX/"
```

| Stage | Core radius | Reported owners | Initial owners including halo | Record archive |
| --- | ---: | ---: | ---: | --- |
| Pilot | 258 | 100,234 | 140,914 | `pilot.records.npz` |
| Calibration | 816 | 1,000,009 | 1,121,041 | `calibration.records.npz` |
| Backup | 2,582 | 10,003,960 | 10,379,296 | `backup.records.npz` (18,307,262,148 bytes) |

For a completed main job, `complete.json` names the output in its `artifact`
field. Each stage has a matching `.run.json` with the observation counts and
array digests, a `.topology.npz` with the certified gateway geometry, and a
`.geometry.json` with its topology receipt. The backup agrees with the retained
reference on 409 initial sector words, 647,856 endpoint bank bytes, and
471,168 detector bits in the shared core over all 48 sweeps. These are
observer records for the registered Mamenas–Visser formation instrument.
[Archived comparison](../../model/candidate_laws/mamenas_visser/openwave/row_11/long_slice/README.md)

## Query without downloading the archive

From the RER checkout, use the record reader with NumPy, `boto3`, and your
authorized AWS profile. The example reads the reference owner’s first and
last booked sweeps. The reader fetches only the necessary S3 byte ranges and
pins the object’s ETag across requests. A live run of this query on the
18.3 GB backup transferred 211,790 bytes. [Query reader and examples](../../model/experiments/mamenas_visser_formation/lss202_records/README.md)

```sh
STAGE=backup
REF=model/candidate_laws/mamenas_visser/openwave/row_11/long_slice
OWNER=$(jq -r '.level202.center' "$REF/audit.json")
QUERY=model.experiments.mamenas_visser_formation.lss202_records
AWS_DEFAULT_REGION="$REGION" python3 -m "$QUERY" \
  "$PREFIX/$STAGE.records.npz" --owner "$OWNER" --sweep 1 --sweep 48
```

Use the full decimal owner address. Sweep numbers start at 1. The query returns
both original click words, their coincident ports, the comparison bytes, and
the run digests. Omit `--owner` and `--sweep` to read only metadata.

## Download or scan a full slice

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
