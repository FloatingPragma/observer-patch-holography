"""Enroll and retrieve the chronological contacts on the four cyclic witnesses."""

import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from hashlib import sha256
import io
import json
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive, S3Object

from ...sector_scan import __main__ as census
from .. import collector_enrollment
from ..candidate_bridges.bookings import SEAMS


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "archive.json"
CLOCK_SWEEPS = (899, 1000)
PORT_EDGES = {
    tuple(sorted(pair)): pair for pair in census.law.LABELLING
}


def clear_paths(graph, start, donor, cut=None):
    parents = {start: None}
    queue = deque([start])
    while queue:
        here = queue.popleft()
        for there in sorted(graph.steps(here, 0)):
            if there[0] == donor or frozenset((here, there)) == cut:
                continue
            if there not in parents:
                parents[there] = here
                queue.append(there)
    return parents


def path_to(parents, end):
    path = []
    while end is not None:
        path.append(end)
        end = parents[end]
    return path[::-1]


def contacts(geometry_path, words_path, run):
    enroll = json.loads(collector_enrollment.RECEIPT.read_text())
    assert enroll["cut"]["topology_digest"] == run["topology_digest"]
    top, words, _ = census.read_inputs(geometry_path, words_path, run)
    graph = census.PortGraph(top, words)
    core = np.flatnonzero(words < census.MISSING)
    reports = []

    def address(node):
        owner, port = node
        return {
            "owner": graph.address(owner),
            "core_row": int(np.searchsorted(core, owner)),
            "port": port,
        }

    def contact(a, b, sweep):
        owner, p = a
        other, q = b
        if owner == other:
            pair = tuple(sorted((p, q)))
            readouts = [[address(a)["core_row"], SEAMS[pair]]]
            orientation = PORT_EDGES[pair]
        else:
            slot = list(top.ports[owner]).index(p)
            back = int(top.reverse_slots[owner, slot])
            assert int(top.neighbors[owner, slot]) == other and top.ports[other, back] == q
            if owner < other:
                orientation = (p, q)
            else:
                orientation = (q, p)
            readouts = [
                [address(a)["core_row"], 30 + slot],
                [address(b)["core_row"], 30 + back],
            ]
        return {
            "a": address(a), "b": address(b), "sweep": sweep,
            "orientation": list(orientation), "bank_indices": readouts,
        }

    def route(path):
        seen = set()
        for node in path[:-1] if path[0] == path[-1] else path:
            assert node not in seen
            seen.add(node)
        bookings = [
            contact(a, b, 10 + 35 * i)
            for i, (a, b) in enumerate(zip(path, path[1:]))
        ]
        assert bookings[-1]["sweep"] < CLOCK_SWEEPS[0]
        return bookings

    def clock(site):
        owner, port = site
        choices = [(owner, q) for q in census.PORT_NEIGHBORS[port]]
        return [
            contact(site, peer, sweep)
            for peer, sweep in zip(sorted(choices)[:2], CLOCK_SWEEPS, strict=True)
        ]

    for witness in enroll["cycle_witnesses"]:
        extended = [r for r in witness["receivers"] if r["remote_clear_gateways"]]
        if len(extended) < 2:
            continue
        donor = int(core[witness["donor_core_row_zero_based"]])
        mark = (donor, witness["marked_port"])
        assert graph.address(donor) == witness["donor_address"]
        assert int(words[donor]) == 1 << mark[1]
        arms = []
        areas = []
        for receiver in extended:
            peer = int(core[receiver["receiver_core_row_zero_based"]])
            entry = peer, receiver["receiver_port"]
            outlet = donor, receiver["donor_outlet_port"]
            assert entry in graph.steps(outlet, 0)
            visited = clear_paths(graph, entry, donor)
            assert len({o for o, _ in visited}) == receiver["remote_owners"]
            areas.append(set(visited))
            terminal = next(site for site in visited if site[0] != peer)
            outward = route([outlet, *path_to(visited, terminal)])
            cycles = []
            if receiver["interowner_cycle_rank"]:
                for a in sorted(visited):
                    for b in sorted(graph.steps(a, 0)):
                        if b not in visited or a[0] >= b[0]:
                            continue
                        around = clear_paths(graph, a, donor, frozenset((a, b)))
                        if b in around:
                            cycles.append(path_to(around, b) + [a])
            loop = route(min(cycles, key=lambda path: (len(path), path))) if cycles else None
            assert bool(loop) == bool(receiver["interowner_cycle_rank"])
            arms.append({
                "receiver": receiver,
                "outward": outward,
                "cycle": loop,
                "arrival_clock": clock(terminal),
            })
        assert all(not (a & b) for i, a in enumerate(areas) for b in areas[:i])
        reports.append({"donor": address(mark), "parent_clock": clock(mark), "arms": arms})
    assert len(reports) == 4 and sum(len(case["arms"]) for case in reports) == 9
    return reports


def archive_client():
    import boto3
    from botocore.config import Config

    return boto3.client("s3", config=Config(max_pool_connections=16))


def open_manifest(source):
    uri = urlsplit(source)
    if uri.scheme != "s3":
        return json.loads(Path(source).read_bytes())
    api = archive_client()
    with io.BufferedReader(S3Object(api, uri.netloc, uri.path.lstrip("/"))) as stream:
        records = RecordArchive(stream)
        return {
            "uri": source, "etag": stream.raw.etag,
            "offsets": records.offsets, "run": records.metadata,
        }


def read(archive, cases):
    uri = urlsplit(archive["uri"])
    assert uri.scheme == "s3"
    api = archive_client()
    target = dict(Bucket=uri.netloc, Key=uri.path.lstrip("/"), IfMatch=archive["etag"])
    bookings = [
        contact
        for case in cases
        for route in (
            case["parent_clock"],
            *(route for arm in case["arms"] for route in (
                arm["outward"], arm["cycle"], arm["arrival_clock"]
            )),
        )
        if route
        for contact in route
    ]
    requests = sorted({
        (contact["sweep"], row)
        for contact in bookings
        for row, _ in contact["bank_indices"]
    })
    owner_count = archive["run"]["core_owners"]

    def sample(request):
        sweep, row = request
        offset = archive["offsets"]["sign_banks"] + 33 * ((sweep - 1) * owner_count + row)
        response = api.get_object(**target, Range=f"bytes={offset}-{offset + 32}")
        assert response["ContentRange"].split("/")[0] == f"bytes {offset}-{offset + 32}"
        with closing(response["Body"]) as body:
            data = body.read()
        assert len(data) == 33
        return data

    with ThreadPoolExecutor(max_workers=16) as pool:
        banks = dict(zip(requests, pool.map(sample, requests), strict=True))
    for contact in bookings:
        (bank,) = {
            banks[contact["sweep"], row][index] for row, index in contact["bank_indices"]
        }
        contact["sign_byte"] = bank
        contact["clipped_negative_count"] = min(4, bank.bit_count())
    return len(requests)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("words", type=Path)
    parser.add_argument("archive_location", help="Original S3 URI or a local record archive manifest")
    parser.add_argument("--geometry", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    archive = open_manifest(args.archive_location)
    cases = contacts(args.topology, args.words, archive["run"])
    if args.geometry:
        print([(case["donor"]["core_row"], [
            (len(arm["outward"]), len(arm["cycle"] or [])) for arm in case["arms"]
        ]) for case in cases])
        return
    requests = read(archive, cases)
    result = {
        "selection_receipt_sha256": sha256(collector_enrollment.RECEIPT.read_bytes()).hexdigest(),
        "archive_uri": archive["uri"],
        "archive_etag": archive["etag"],
        "topology_digest": archive["run"]["topology_digest"],
        "word_digest": archive["run"]["records_sha256"]["words"],
        "requested_33_byte_archived_banks": requests,
        "cases": cases,
    }
    payload = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif payload != RECEIPT.read_text():
        raise ValueError("Bank replay differs")
    print(f"{requests} bank range requests, {33 * requests:,} record bytes")


if __name__ == "__main__":
    main()
