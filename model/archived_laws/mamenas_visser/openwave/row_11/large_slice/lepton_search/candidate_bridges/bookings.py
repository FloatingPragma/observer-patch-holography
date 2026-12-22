"""Read sparse archived sign banks for selected clock-bridge candidates."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import gzip
from hashlib import sha256
import io
from itertools import combinations
import json
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_records import (
    OWNER_SIZE,
    RecordArchive,
    S3Object,
)

from .. import measure as clocks
from .screen import HERE, RADIUS, ordered_end_pairs


DISCOVERY = (47, 101, 250, 500)
HELD = (601, 750, 899, 1_000)
SWEEPS = DISCOVERY + HELD
SUBSET = 8
SEAMS = {tuple(sorted(pair)): idx for idx, pair in enumerate(clocks.law.LABELLING)}


def indices(path, gateway_ports):
    a, b, _, c, _, d = path["owner_rows"]
    start, entry_b, exit_b, entry_c, exit_c, finish = path["ports"]
    _, middle_b, _ = path["first_internal_relay"]
    _, middle_c, _ = path["second_internal_relay"]

    def gateway(x, y, p, q):
        return ((x, 30 + gateway_ports[x].index(p)), (y, 30 + gateway_ports[y].index(q)))

    def internal(x, p, q):
        return ((x, SEAMS[tuple(sorted((p, q)))]),)

    return (
        gateway(a, b, start, entry_b),
        internal(b, entry_b, middle_b),
        internal(b, middle_b, exit_b),
        gateway(b, c, exit_b, entry_c),
        internal(c, entry_c, middle_c),
        internal(c, middle_c, exit_c),
        gateway(c, d, exit_c, finish),
    )


def earlier_settings(table, epochs):
    return [
        [start, finish, table[start][0]]
        for start, finish in combinations(epochs, 2)
        if table[start][0] > 0 and table[start][0] == table[finish][-1]
    ]


def run(records, topology_path, confirmed_donors=None):
    import boto3
    from botocore.config import Config

    census = json.loads((HERE / "bridge-geometry.json").read_text())
    paths = census["paths"][:SUBSET]
    selection = "first eight shortest paths in full owner and port order"
    donor_digest = None
    if confirmed_donors is not None:
        donor_data = gzip.decompress(confirmed_donors.read_bytes())
        donor_digest = sha256(donor_data).hexdigest()
        confirmed = {row["owner"] for row in json.loads(donor_data) if row["mark_passes_both_panels"]}
        shortest = census["shortest_clear_contact_legs"]["7"]
        paths = [path for path in census["paths"][:shortest] if path["owner_addresses"][0] in confirmed]
        selection = "all shortest paths passing the two-panel donor click filter"
    assert all(
        len(path["first_internal_relay"]) == len(path["second_internal_relay"]) == 3
        for path in paths
    )
    rows = sorted({row for path in paths for row in path["owner_rows"]})
    with np.load(topology_path, allow_pickle=False) as geometry:
        assert geometry["digest"].item() == census["topology_digest"]
        core = np.flatnonzero(geometry["distance"] <= RADIUS)
        ports = dict(zip(rows, geometry["ports"][core[rows]].tolist(), strict=True))

    uri = urlsplit(records)
    if uri.scheme != "s3" or not uri.netloc or len(uri.path) < 2:
        raise ValueError("Supply the original s3:// archive URI")
    api = boto3.client("s3", config=Config(max_pool_connections=24))
    with io.BufferedReader(S3Object(api, uri.netloc, uri.path.lstrip("/"))) as stream:
        archive = RecordArchive(stream)
        assert archive.metadata["topology_digest"] == census["topology_digest"]
        assert archive.metadata["records_sha256"]["words"] == census["sector_words_sha256"]
        etag = stream.raw.etag
        size = stream.raw.size

    location = dict(Bucket=uri.netloc, Key=uri.path.lstrip("/"), IfMatch=etag)

    def sample(request):
        row, sweep = request
        if sweep == 0:
            start = archive.offsets["owner_bytes"] + OWNER_SIZE * row
            width = OWNER_SIZE
        else:
            start = archive.offsets["sign_banks"] + 33 * ((sweep - 1) * archive.owner_count + row)
            width = 33
        end = start + width - 1
        response = api.get_object(**location, Range=f"bytes={start}-{end}")
        assert response["ContentRange"] == f"bytes {start}-{end}/{size}"
        with closing(response["Body"]) as body:
            raw = body.read()
        assert len(raw) == width
        return int.from_bytes(raw, "big") if sweep == 0 else list(raw)

    requests = [(row, sweep) for row in rows for sweep in (0, *SWEEPS)]
    with ThreadPoolExecutor(max_workers=24) as pool:
        samples = dict(zip(requests, pool.map(sample, requests), strict=True))

    results = []
    for path in paths:
        for row, owner in zip(path["owner_rows"], path["owner_addresses"], strict=True):
            assert samples[row, 0] == int(owner)
        lookup = indices(path, ports)
        signs = {sweep: [] for sweep in SWEEPS}
        for sweep in SWEEPS:
            for contact in lookup:
                (bank,) = {samples[row, sweep][idx] for row, idx in contact}
                signs[sweep].append(bank)
        table = {sweep: [min(4, bank.bit_count()) for bank in banks] for sweep, banks in signs.items()}
        discovery = earlier_settings(table, DISCOVERY)
        held = earlier_settings(table, HELD)
        replicated = sorted({pair[2] for pair in discovery} & {pair[2] for pair in held})
        traces = []
        for times in combinations(SWEEPS, 7):
            counts = [table[sweep][leg] for leg, sweep in enumerate(times)]
            if counts[0] > 0 and counts[0] == counts[-1] and all(counts[i] > 0 for i in (1, 2, 4, 5)):
                traces.append(list(times))
        first, last = ordered_end_pairs(path["owner_rows"], path["ports"])
        results.append({
            "path": path,
            "archive_sign_banks": signs,
            "clipped_counts": table,
            "earlier_to_later_discovery": discovery,
            "earlier_to_later_held": held,
            "replicated_settings": replicated,
            "all_leg_traces": traces,
            "same_ordered_clock_pair": first == last,
            "clock_port_pairs": [first, last],
        })
    result = {
        "schema": "oph.mamenas-visser.lss202.nonneighbor-clock-bridge-bookings.v1",
        "archive_uri": records,
        "archive_etag": etag,
        "topology_digest": census["topology_digest"],
        "selection": selection,
        "discovery_sweeps": DISCOVERY,
        "held_sweeps": HELD,
        "sample_requests": len(requests),
        "sample_payload_bytes": len(rows) * (OWNER_SIZE + len(SWEEPS) * 33),
        "candidates": results,
    }
    if donor_digest is not None:
        result["donor_records_uncompressed_sha256"] = donor_digest
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records")
    parser.add_argument("topology", type=Path)
    parser.add_argument("--confirmed-donors", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.records, args.topology, args.confirmed_donors)
    path = HERE / ("bridge-confirmed-bookings.json" if args.confirmed_donors else "bridge-bookings.json")
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("Bridge booking receipt differs")
    for candidate in result["candidates"]:
        print(candidate["path"]["owner_rows"][0], candidate["replicated_settings"],
              candidate["all_leg_traces"], candidate["same_ordered_clock_pair"])


if __name__ == "__main__":
    main()
