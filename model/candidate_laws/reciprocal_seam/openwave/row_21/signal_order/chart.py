"""Radius-six physical chart and central first receipts from both electric Level 202 cuts."""

import argparse
from bisect import bisect_right
from collections import deque
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack, unpack
from urllib.request import Request, urlopen

from tools.strict_json import load
from ....experiments.causal_order.versioned_repair import distances
from ...receipts import matches


HERE = Path(__file__).resolve().parent
OUT = HERE / "chart.json"
REGISTER = HERE.parents[2] / "observer_tests/causality/causal-reading.json"
RELEASE = "20261203-electric-seams-v1"
ROOT = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/"
CENTRE = 1597151118
RADIUS = 6
CUTS = ("level202-r3000", "level202-r7904")
ROW_COLUMNS = ["address", *CUTS, "neighbors", "reverse", "ports", "electric_hex", "native_hex"]
WIDTH = {"keys.u64": 8, "rows.u8": 48, "core-mask.u8": 1, "ports.u8": 3,
         "neighbors.u32": 12, "reverse.u8": 3, "electric.i8": 8}


def fetch(path, *, first=0, size, total):
    """Use a strict byte range for large public objects; read small indices whole."""
    partial = (first, size) != (0, total)
    headers = {"Range": f"bytes={first}-{first + size - 1}"} if partial else {}
    with urlopen(Request(ROOT + path, headers=headers), timeout=45) as response:
        if partial and (response.status != 206 or response.headers["Content-Range"] !=
                        f"bytes {first}-{first + size - 1}/{total}"):
            raise ValueError(f"Incorrect byte range for {path}")
        data = response.read(size + 1)
    if len(data) != size:
        raise ValueError(f"Incorrect byte count for {path}")
    return data


def acquire(cut, register, archive=None):
    if archive is None:
        with urlopen(ROOT + cut + "/manifest.json", timeout=45) as source:
            raw = source.read(65536)
    else:
        raw = (archive / cut / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    if (sha256(raw).hexdigest() != register["manifest_sha256"][cut] or
            manifest["release"] != RELEASE or manifest["run"] != cut):
        raise ValueError("Unexpected archive manifest")
    files = manifest["files"]
    count = manifest["owners"]

    def read(path, first=0, size=None):
        total = files[path]["bytes"]
        if size is None:
            size = total
        if archive is None:
            return fetch(path, first=first, size=size, total=total)
        member = archive / path
        if member.stat().st_size != total:
            raise ValueError(f"Incorrect member size for {path}")
        with member.open("rb") as source:
            source.seek(first)
            data = source.read(size)
        if len(data) != size:
            raise ValueError(f"Short material read for {path}")
        return data

    def index(name):
        path = f"api/{cut}/{name}.json"
        data = read(path)
        if sha256(data).hexdigest() != files[path]["sha256"]:
            raise ValueError(f"Incorrect index digest for {path}")
        return json.loads(data)

    @cache
    def page(name, number):
        width = WIDTH[name]
        path = f"{cut}/material/{name}"
        if files[path]["bytes"] != width * count:
            raise ValueError(f"Unexpected table width for {path}")
        start = 256 * number
        if not 0 <= start < count:
            raise ValueError("Physical gateway outside the archived owner table")
        return read(path, first=width * start, size=width * min(256, count-start))

    def word(name, i):
        number, pos = divmod(i, 256)
        return page(name, number)[WIDTH[name]*pos:WIDTH[name]*(pos+1)]

    def key(i):
        return int.from_bytes(word("keys.u64", i), "little")

    directory = index("material-index")
    start = (bisect_right(directory["first_keys_by_page"], CENTRE) - 1) * directory["owners_per_page"]
    stop = min(start + directory["owners_per_page"], count)
    while start < stop:
        middle = (start + stop) // 2
        if key(middle) < CENTRE:
            start = middle + 1
        else:
            stop = middle
    if key(start) != CENTRE:
        raise ValueError("Could not locate the central observer")

    records = {}
    locations = {}
    seen = {start}
    pending = deque([(start, 0)])
    while pending:
        i, distance = pending.popleft()
        address = key(i)
        if word("core-mask.u8", i) != b"\x01" or address in records:
            raise ValueError("Expected distinct reporting owners throughout the chart")
        peers = unpack("<3I", word("neighbors.u32", i))
        records[address] = [list(map(key, peers)), list(word("reverse.u8", i)),
                            list(word("ports.u8", i)), word("electric.i8", i).hex(), word("rows.u8", i).hex()]
        locations[address] = i
        for other in peers:
            if distance < RADIUS and other not in seen:
                seen.add(other)
                pending.append((other, distance + 1))

    versions = index("versions")
    path = f"api/{cut}/version-entries.bin"
    offsets = versions["offsets"][:RADIUS+2]
    if (versions["entry_bytes"] != 9 or versions["entries_sha256"] != files[path]["sha256"]
            or int(versions["observer"]) - int(directory["key_offset_base"]) != CENTRE
            or versions["key_offset_base"] != directory["key_offset_base"]):
        raise ValueError("Central journal index disagrees with the material index")
    entries = read(path, size=9*offsets[-1])
    if sha256(entries).hexdigest() != register["first_receipt_prefix_sha256"]:
        raise ValueError("Different central first receipts")
    return records, locations, (offsets, entries.hex())


def reacquire(archive=None):
    register = load(REGISTER)
    small, large = (acquire(cut, register, archive) for cut in CUTS)
    if small[0] != large[0] or small[2] != large[2]:
        raise ValueError("The intersecting observer records differ on the two cuts")
    return {
        "release": RELEASE, "centre": CENTRE, "physical_radius": RADIUS,
        "manifest_sha256": {cut: register["manifest_sha256"][cut] for cut in CUTS},
        "row_columns": ROW_COLUMNS,
        "owners": [[a, small[1][a], large[1][a], *small[0][a]] for a in sorted(small[0])],
        "version_offsets": small[2][0], "first_receipt_bytes_hex": small[2][1],
    }


def load_chart(record=None):
    if record is None:
        record = load(OUT)
    registered = load(REGISTER)
    if (record["release"] != registered["release"] or record["manifest_sha256"] != registered["manifest_sha256"]
            or type(record["centre"]) is not int or record["centre"] != CENTRE
            or type(record["physical_radius"]) is not int or record["physical_radius"] != RADIUS
            or record["row_columns"] != ROW_COLUMNS):
        raise ValueError("Chart identity differs from the registered Level 202 comparison")
    rows = {}
    for address, small, large, peers, reverse, ports, electric_hex, native_hex in record["owners"]:
        raw = bytes.fromhex(native_hex)
        if (any(type(i) is not int for i in (address, small, large, *peers, *reverse, *ports))
                or len(raw) != 48 or raw[47] != 1 or len(peers) != 3 or len(set(peers)) != 3 or len(reverse) != 3
                or len(ports) != 3 or len(set(ports)) != 3 or address in rows or min(small, large) < 0):
            raise ValueError("Malformed native chart row")
        ranks = [rank or None for rank in unpack("<3H", raw[8:14])]
        if any(rank and not raw[7] & (1 << slot) for slot, rank in enumerate(ranks)):
            raise ValueError("A ranked service lacks a local appointment")
        rows[address] = {"neighbors": peers, "reverse": reverse, "ports": ports, "ranks": ranks,
                         "native_hex": native_hex, "electric": list(unpack("8b", bytes.fromhex(electric_hex))),
                         "archive_rows": [small, large]}
    for address, row in rows.items():
        for slot, (peer, back) in enumerate(zip(row["neighbors"], row["reverse"], strict=True)):
            if not 0 <= back < 3 or not 0 <= row["ports"][slot] < 12:
                raise ValueError("Invalid native gateway port or reverse slot")
            if peer in rows:
                other = rows[peer]
                own_vote = bytes.fromhex(row["native_hex"])[7] & (1 << slot)
                peer_vote = bytes.fromhex(other["native_hex"])[7] & (1 << back)
                if (other["neighbors"][back] != address or other["reverse"][back] != slot
                        or other["ranks"][back] != row["ranks"][slot]
                        or bool(row["ranks"][slot]) != bool(own_vote and peer_vote)):
                    raise ValueError("Gateway enrollment, address or rank differs between its ends")
    ball = {CENTRE}
    for _ in range(RADIUS):
        if not ball.issubset(rows):
            raise ValueError("Missing an interior physical owner")
        ball |= {peer for address in ball for peer in rows[address]["neighbors"]}
    if ball != set(rows):
        raise ValueError("The deposit is not the complete physical radius-six chart")
    return rows


def first_receipts(record=None):
    if record is None:
        record = load(OUT)
    registered = load(REGISTER)
    words = bytes.fromhex(record["first_receipt_bytes_hex"])
    offsets = record["version_offsets"]
    if (sha256(words).hexdigest() != registered["first_receipt_prefix_sha256"] or
            len(offsets) != RADIUS+2 or any(type(i) is not int for i in offsets)
            or offsets != sorted(offsets) or offsets[0] != 0
            or len(words) != 9 * offsets[-1]):
        raise ValueError("Malformed central receipt prefix")
    result = {}
    for version, (a, b) in enumerate(zip(offsets[:-1], offsets[1:], strict=True)):
        for address, kind in iter_unpack("<QB", words[9*a:9*b]):
            if address in result:
                raise ValueError("Duplicate central first receipt")
            result[address] = (version, *divmod(kind, 4))

    # The prefix digest authenticates the packed words; version boundaries live
    # in a different archive member. Reconstruct the entire first-receipt tuple.
    rows = load_chart(record)
    graph = {a: [(s, peer) for s, peer in enumerate(row["neighbors"])
                 if peer in rows and row["ranks"][s] is not None] for a, row in rows.items()}
    expected = {CENTRE: (0, 3, bytes.fromhex(rows[CENTRE]["native_hex"])[0])}
    for slot, peer in graph[CENTRE]:
        for origin, hops in distances(graph, peer).items():
            if hops < RADIUS:
                arrival = (hops + 1, slot, bytes.fromhex(rows[origin]["native_hex"])[0])
                expected[origin] = min(arrival, expected.get(origin, arrival))
    if result != expected:
        raise ValueError("Central receipt versions, ingress slots or loads differ from the enrolled chart")
    return result


def verify_archive(archive=None):
    record = reacquire(archive)
    if not matches(OUT, record):
        raise ValueError("Archive chart differs from the deposit")
    return record


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    inputs = cli.add_mutually_exclusive_group()
    inputs.add_argument("--reacquire", action="store_true", help="check the deposit against both public cuts")
    inputs.add_argument("--archive", type=Path, help="check both cuts from a local observations directory")
    args = cli.parse_args()
    record = verify_archive(args.archive) if args.reacquire or args.archive else load(OUT)
    rows = load_chart(record)
    print(f"Verified {len(rows)} physical owners and {len(first_receipts(record))} central first receipts.")
