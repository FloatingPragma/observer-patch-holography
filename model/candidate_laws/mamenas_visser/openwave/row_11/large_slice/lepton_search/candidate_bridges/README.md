# Matched-end bridges on the 10-million-cell archive

The archive supplies two particularly clean seven-contact settings for an
inter-owner receiver test. The first and final gateways have the same ordered
native port pair and the same nonzero clipped booking setting. The identity
of the two registered local turns makes their charged clock lines coincide
in the local analyzer convention. This closes the clock-menu mismatch for
the endpoint settings of these bridges. A phase-sensitive comparison
and the independent physical energy and work reads remain open.
[Geometry census and addresses](bridge-geometry.json) · [Recorded bookings](bridge-bookings.json)

## Which records enroll a bridge

Every reported owner has exactly one nonneighbor gateway when the topology
halo is included. Consecutive nonneighbor gateways through different ports
of the same owner are therefore unavailable. Enumerate four distinct
recorded owners A–B–C–D with a nonneighbor first and final gateway and an
antipodal middle gateway. The middle gateway has zero native turn. In a
fresh retained comparison its SWAP projection can nevertheless transfer
an isolated mark. Internal seam paths join the entry and exit ports at B
and C.

There are 19,989,844 directed four-owner geometries in the archived core.
Both internal geometric distances are two seams on every geometry. Compare
the recorded sector words. Require a singleton at the first gateway and
clear at every other gateway port on the route. This gives 149 geometries.
A clear relay at each intermediate owner leaves **124** candidates. The
shortest clear relays give **91 seven-contact** paths. Forty-two of these
have identical ordered first and final gateway port pairs.
[Exact finite screen](screen.py) · [Original receiver comparison](../../same_arrival_recoil/README.md)

## Which settings the archive actually records

Use the first eight of the 91 shortest paths in full owner and port order.
Read the archived comparison banks at sweeps 47, 101, 250 and 500 for
discovery and sweeps 601, 750, 899 and 1,000 for confirmation. Read the two
copies of each shared gateway bank and require equality. A confirmed
endpoint setting is an earlier first-gateway and later final-gateway
nonzero clipped count that agrees in both panels. Five of the eight paths
meet this criterion. Four paths also have a seven-booking word on strictly
increasing sampled sweeps, with positive internal counts and equal nonzero
end counts. Two paths meet both criteria and use the same ordered generator
at both ends.

| Source archive row | Ordered endpoint ports | Sampled sweep word | Clipped counts |
| --- | --- | --- | --- |
| 891141 | 8, 10 | 47, 250, 500, 601, 750, 899, 1000 | 3, 3, 4, 4, 2, 4, 3 |
| 1075825 | 10, 8 | 47, 101, 250, 500, 601, 750, 1000 | 4, 3, 4, 2, 4, 3, 4 |

Seventeen of the shortest paths also pass both marked-port click panels in
the separate donor census. Eight reproduce a matched endpoint setting and
five have a complete chronological word on the eight sampled cuts. Source
row **4405301**, port **10**, passes both screens with the same ordered end
generator `(8,10)`. Both stations click in three early cuts and all four
held cuts. One of its four chronological templates uses sweeps
`47, 101, 250, 500, 750, 899, 1000` and clipped settings
`4, 2, 3, 2, 2, 2, 4`. [Cross-enrolled bookings](bridge-confirmed-bookings.json) ·
[Two-station donor records](../archive-donors.json.gz)

Rows above are zero-based indices in the archive. The receipt gives full
owner addresses and both internal relay paths. The measured bins and
topology fix settings for an isolated follow-up with the outcomes still
to be read. The archived formation run uses independent stocks and fixed
sector labels throughout. The selected sweep words are reproducible
setting templates for fresh retained comparisons.

In the corresponding ideal retained instrument with one mark and seven
clear stocks on seven successive edges, only the all-swap term in each
sign word can reach the last port. The amplitude factor per booked edge
is one half in magnitude. Summing the squared amplitudes over the 128
sign words gives far-end arrival probability (1/128) per start, before
any clock or phase admission. This is a finite prediction conditional on
the stated retained comparison and isolated schedule. Scope a follow-up
with terminal charge and line reads, a phase-sensitive two-end comparison,
and an independent work ledger. A matched clock spectrum supplies no
species assignment.

## Read the marked line across the bridge

The first two ordered-generator witnesses give five distinct
seven-booking templates, and the cross-enrolled witness gives four.
Replay every template with fresh retained comparisons, one
prepared marked line at the source and clear stocks at the other seven
ports. Keep the failed starts and both signs at each booked contact. Both
simulated stations read the arriving mark in the shared endpoint frame.
For each template, each of the 128 sign words has one all-swap term on the
arrival. The terminal detector compares the marked rotation product on
that term to each of the three starting lines.

Every prepared line arrives in **1/128** of original starts on this
instrument. The least same-line probability among accepted arrivals is
**79.91%**, with a simultaneous 99% counting lower bound of **78.67%**
across both station banks, all nine templates and all three input lines.
Parking the turns leaves the same arrival probability and gives no changed
line. Cutting one gateway gives zero far arrivals. The active turns
therefore transmit the marked line with a resolved, nonzero error. The
prepared rungs are orbital labels of one marked carrier. Species
assignment requires independent charged and neutral product records.
[Prepared line comparison](../bridge-line-read.json.gz)

## Replay

Start at the RER root with an authorized archive reader. The topology uses
about 132 MB, the initial words use about 20 MB, and the eight-path booking
queries use 10,112 payload bytes plus archive header reads.

```sh
PREFIX=s3://oph-lss202-484819296236-us-east-1/runs/20261130-c091c67393-visser-10m-1000sweep
WORK=$(mktemp -d)
aws s3 cp --region us-east-1 "$PREFIX/full.topology.npz" "$WORK/topology.npz"
export AWS_DEFAULT_REGION=us-east-1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python - "$PREFIX/full.records.npz" "$WORK/words.bin" <<'PY'
import hashlib
import sys
from pathlib import Path
from model.experiments.mamenas_visser_formation.lss202_records import (
    RecordArchive, open_source, read_bytes,
)
with open_source(sys.argv[1]) as stream:
    archive = RecordArchive(stream)
    words = read_bytes(stream, archive.offsets["words"], 2 * archive.owner_count)
    assert hashlib.sha256(words).hexdigest() == archive.metadata["records_sha256"]["words"]
Path(sys.argv[2]).write_bytes(words)
PY
PKG=model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.candidate_bridges
.venv/bin/python -B -W error -m "$PKG.screen" "$WORK/topology.npz" "$WORK/words.bin"
.venv/bin/python -B -W error -m "$PKG.bookings" "$PREFIX/full.records.npz" "$WORK/topology.npz"
RESULTS=model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search
.venv/bin/python -B -W error -m "$PKG.bookings" "$PREFIX/full.records.npz" "$WORK/topology.npz" \
  --confirmed-donors "$RESULTS/archive-donors.json.gz"
.venv/bin/python -B -W error -m "${PKG%.*}.bridge_line_read" \
  "$RESULTS/candidate_bridges/bridge-bookings.json" \
  "$RESULTS/candidate_bridges/bridge-confirmed-bookings.json"
```
