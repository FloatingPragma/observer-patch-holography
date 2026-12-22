# Query LSS 202 observer records

An LSS 202 archive stores the sector word at preparation, eight-shot comparison
banks for each sweep, and two stations’ independent detector words. An extract
returns the selected owners’ original words, the ports where both stations
clicked, and the run identifiers and digests supplied in the archive.

Run from the RER checkout. Supply full decimal native addresses and one-based
sweep numbers. Without `--sweep`, the query reads every sweep for the selected
owners. Without `--owner`, it prints the run metadata.

```sh
QUERY=model.experiments.mamenas_visser_formation.lss202_records
python3 -m "$QUERY" /path/to/records.npz --owner "$OWNER" --sweep 1 --sweep 48
python3 -m "$QUERY" s3://private-bucket/run/records.npz --owner "$OWNER" --sweep 48
```

The S3 form uses `boto3` and the caller’s AWS access to the private object. It
resolves owners by binary search in their fixed-width address array, fetches the
selected words by byte range, and pins the object ETag across reads. The stored
NPZ format permits these byte offsets. The same layout is used by the runner.
The extract carries the archive’s digests as provenance. A full integrity check
covers every array byte. [LSS 202 output format](../LSS202.md#run-the-100234-owner-replay) ·
[S3 GetObject ranges](https://docs.aws.amazon.com/AmazonS3/latest/API/API_GetObject.html)

For a broad analysis, run the Python computation on the EC2 host. Map the
stored arrays read-only, process them in blocks, and return the measurements or
aggregates. Mapping a file requires neither an extracted copy nor room in RAM
for the entire archive. Keep the original archive, certified topology, source
identity, and benchmark receipt together in private durable storage.
Systems Manager Run Command can execute the scan on a running managed instance
and return its stdout through the AWS API. The sparse S3 query works while the
instance is stopped. [Systems Manager Run Command](https://docs.aws.amazon.com/systems-manager/latest/userguide/run-command.html)

```python
import numpy as np

from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive

popcount = np.array([word.bit_count() for word in range(4096)], dtype=np.uint8)
coincident_ports = 0
with open("/path/to/records.npz", "rb") as stream:
    run = RecordArchive(stream)
    words = run.map_array("click_words")
    for start in range(0, run.owner_count, 1_000_000):
        a, b = words[-1, start:start + 1_000_000, :].T
        coincident_ports += int(popcount[a & b].sum())
print(coincident_ports)
```
