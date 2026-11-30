# Protected-sector routes in the 79-million-owner formation archive

The initial sector records of all **79,268,446** reported level-202 owners
contain all 4,096 twelve-port words. **5,463 independent sector-zero cycles**
cross between owners through native gateways. The earlier 409-owner chart
contained no such cycle. The large scan reconstructs a 44-port closed route
through 14 gateways using only ports where the initial read was sector zero.
[Full census](results.json) · [Large archive and acquisition](../aws_run.json) ·
[Earlier winding experiment](../../../row_29/wide_dispersion/README.md)

| Recorded sector used throughout the route | Gateways inside the reported core | Independent inter-owner cycles | Most gateway endpoints in a component | Upper bound on owners in one component |
| --- | ---: | ---: | ---: | ---: |
| Zero | 29,721,746 | 5,463 | 72 | 37 |
| One | 29,720,155 | 5,562 | 70 | 36 |

The program joins native internal neighbors with the selected sector and
reciprocal gateways with matching sectors. It replaces the connected internal
ports of each owner by a spanning tree on their active gateway endpoints.
If that graph has \(V\) endpoints, \(E\) connections and \(C\) components, its
inter-owner cycle rank is \(E-V+C\). The direct replay removes each gateway
that closed a component, then searches the original port graph for an
alternative route. It reconstructs one route for every such closure in both
sectors. For sector zero, the routes cross 6 gateways in 5,428 cases, 10 in
34 cases and 14 in one. The 44-port witness is the longest even route among
these reconstructed closures.

A direct raw-port graph audit of the 409-owner reference independently
recovers its 140 sector-zero gateways and zero inter-owner cycle rank. On the
same geometry with every recorded port replaced by a clear control, the
counter finds 576 gateways in one component and cycle rank 168. The two
held routes from the main S3 archive give 316 identical pairs of recorded
gateway banks and 7,248 reproduced detector bits, using the individual signs
and observer draws. The 22-port route uses every recorded sweep. The 44-port
route compares both endpoint sweeps and replays the first one from preparation.
[Route audit and fragment digests](route_audit.json) ·
[Active retained comparison on both routes](../../../row_29/moving_reference/README.md)

A route confined to one recorded sector cannot leave its connected component
while it uses only the admitted internal links and gateways. Each inter-owner
component contains half as many gateways as active gateway endpoints. A
connected component with 36 gateways can reach at most 37 owners. This gives a
finite reach bound for a marker with that transit rule on the reported core.
It leaves open transit through other sectors, a different preparation and a
collective neutral mode. Membership in the graph measures connectivity of the
prepared channels. The photon premise also needs the emitter and absorber
counts, both transverse components, and a calibrated dispersion on the same
retained mode.

## Single-mark sources and two candidate collectors

There are **232,016** single-mark owners. Of these, **101,484** have at least
two sector-zero gateways to other reported owners, each connected by clear
internal ports to a neighbor of the mark. The scan counts this opportunity
from the initial sector words and the certified routing. The mass-blind
continuation test measures collector energies and joined daughter events
with calibrated cold readers and a work ledger on two actual contacts.
[Two-clock daughter test](../lepton_search/README.md)

## Replay

The census checks the topology digest, the archived sector word digest and the
full 52-byte core address digest reconstructed from the packed topology. The
reported core includes only owners with recorded words. Run from the RER
checkout with NumPy, a C++17 compiler and an AWS profile with access to the
archive. `boto3` is required for the range reader. The downloads are a
551,133,805-byte topology and 158,536,892 bytes of sector words.
[S3 access guide](../../../../../../../docs/research/LSS202_DATA.md)

```sh
WORK=$(mktemp -d)
PREFIX=s3://oph-lss202-484819296236-us-east-1/runs/20261130-48sweep-iqYe4d-linear
PACKET=model/candidate_laws/mamenas_visser/openwave/row_11/large_slice
aws --region us-east-1 s3 cp "$PREFIX/full.topology.npz" "$WORK/topology.npz"
AWS_DEFAULT_REGION=us-east-1 .venv/bin/python - "$PREFIX/full.records.npz" "$WORK/words.bin" <<'PY'
from pathlib import Path
import sys
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive, open_source

with open_source(sys.argv[1]) as stream, Path(sys.argv[2]).open("xb") as output:
    records = RecordArchive(stream)
    stream.seek(records.offsets["words"])
    remaining = 2 * records.owner_count
    while remaining:
        block = stream.read(min(remaining, 8 * 2**20))
        if not block:
            raise OSError("Incomplete sector array")
        output.write(block)
        remaining -= len(block)
PY
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.sector_scan \
  "$WORK/topology.npz" "$WORK/words.bin" "$PACKET/aws_run.json" "$WORK/results.json"
cmp "$WORK/results.json" "$PACKET/sector_scan/results.json"
```

With the same topology, replay the six-owner fragment using the exact cycle
and observer rows deposited with the active experiment.

```sh
ROUTES=model/candidate_laws/mamenas_visser/openwave/row_29/moving_reference
.venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.sector_scan.verify_route \
  "$WORK/topology.npz" "$ROUTES/full_zero_cycle.json" "$ROUTES/full_observer_fragment.json.gz"
```
