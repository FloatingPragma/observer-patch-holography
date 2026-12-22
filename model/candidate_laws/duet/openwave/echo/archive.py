"""Check the sender packets and remove repeat information before storage.

The compact record keeps every free proposal, both answer masks, every
pre-comparison price, and the signed reading on each free load question.
Decode back to the full packet hashes before analysing any release.
"""

from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import struct
import sys

HERE = Path(__file__).parent
DATA = HERE / "returns.gz"
PIN = HERE / "manifest.json"
QUESTIONS = ("load", "face", "reserve")


def encode(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()


@cache
def layout():
    # Address book from an independent published L0 packet. No candidate import.
    data = gzip.decompress((HERE.parent / "row_04/reserve_pulse.json.gz").read_bytes())
    original = json.loads(data)["actual"]["journal"]
    assert sha256(encode(original)).hexdigest() == (
        "88d6150851dd5ac7c03c6b93323383335aac41c14c2a4d8ec6af88680297d163"
    )
    pairs, faces = {}, {}
    for packet in original:
        table = faces if packet["kind"] == "face" else pairs
        assert table.setdefault(packet["index"], packet["homes"]) == packet["homes"]
    edges = [pairs[i] for i in range(30)]
    rings = [faces[i] for i in range(12)]
    assert all(x < y for x, y in edges)
    boundaries = [[k for k, e in enumerate(edges) if set(e) <= set(f)] for f in rings]
    assert all(len(b) == 5 for b in boundaries)
    addresses = {}
    for kind, table in enumerate((edges, rings, edges)):
        for i, homes in enumerate(table):
            for side in range(len(homes)):
                addresses[kind, i, side] = homes
    return edges, boundaries, addresses


def compact(data):
    _, _, addresses = layout()
    codes = {op: k for k, op in enumerate(addresses)}
    start = data["start"]
    head = encode([data["packets"][:start], data["versions"], data["delivery"]])
    body = bytearray(struct.pack("<I", len(head)) + head)
    for k, i, j, mask, kept, _, before, *_ in data["packets"][start:]:
        body.extend([codes[k, i, j], mask, kept, *before["reserve2"]])
        if k == 0:
            body.append(before["electric"][0] + 1)
    return body


def unpack(key, raw):
    edges, rings, addresses = layout()
    offers = list(addresses)
    size = 4 + struct.unpack("<I", raw[:4])[0]
    rows, versions, delivery = json.loads(raw[4:size])
    start = len(rows)
    writer, pressure, _ = key
    edge = edges.index([0, writer])
    assert rows[-1][:3] == [2, edge, 1] and rows[-1][5] == "transferred"
    assert sum(row[5] == "strict" for row in rows) == 1
    paid = [6] * 20
    paid[0 if pressure == writer else pressure] += 12
    endpoints = [0, writer]
    active = False
    for k, i, j, mask, kept, outcome, before, after, readings in rows:
        assert [k, i, j] == ([2, edge, 1] if active else [0, edge, 0])
        assert mask in range(4) and kept == 0
        assert before == dict(
            reserve2=[paid[h] for h in endpoints],
            load=[1, 1] if active else [2, 0],
            electric=[-int(active)],
        )
        if mask != 3:
            assert outcome == "waiting" and before == after and not readings
        elif not active:
            assert outcome == "strict" and len(readings) == 4
            assert set(readings[2:]) <= {3, 4}
            paid[0], paid[writer] = paid[writer] + 1, paid[0] + 1
            active = True
        else:
            assert outcome == "transferred" and not readings
            paid[0] += 1
            paid[writer] -= 1
        assert after == (
            dict(load=[1, 1], electric=[-1], reserve2=[paid[h] for h in endpoints])
            if active
            else before
        )
    assert paid[0] == 8 and paid[pressure] == 18 and sum(paid) == 134
    counts = [start if h in endpoints else 0 for h in range(20)]
    pos = size
    while pos < len(raw):
        code, mask, kept = raw[pos : pos + 3]
        pos += 3
        k, i, j = offers[code]
        homes = addresses[k, i, j]
        q = list(raw[pos : pos + len(homes)])
        pos += len(homes)
        assert q == [paid[h] for h in homes]
        assert mask < 1 << len(homes) and kept & mask == kept
        for h in homes:
            counts[h] += 1
        e = [-int(x == edge) for x in (rings[i] if k == 1 else [i])]
        if k == 0:
            assert raw[pos] == e[0] + 1
            pos += 1
        before = dict(load=[1] * len(homes), reserve2=q, electric=e)
        outcome = "waiting"
        if mask == (1 << len(homes)) - 1:
            if k == 2:
                payer, other = homes[j], homes[1 - j]
                outcome = "empty_reserve"
                if paid[payer] > 6:
                    paid[payer] -= 1
                    paid[other] += 1
                    outcome = "transferred"
            else:
                outcome = ("quiet", "stable")[k]
        after = dict(before, reserve2=[paid[h] for h in homes])
        rows.append([k, i, j, mask, kept, outcome, before, after, []])
    assert pos == len(raw) and counts == versions
    # Previous-version union delivers every home tape, including waits.
    bank = [{i} for i in range(20)]
    for _ in range(delivery):
        old = bank
        bank = [s.copy() for s in old]
        for x, y in edges:
            bank[x].update(old[y])
            bank[y].update(old[x])
    assert all(len(b) == 20 for b in bank)
    return dict(packets=rows, versions=versions, key=list(key), delivery=delivery, start=start)


def index():
    for key in product((1, 6), (1, 6), range(128)):
        yield key, "%d-%d-%03d.json.gz" % key


def extract(folder):
    manifest = (folder / "manifest.json").read_bytes()
    blocks = bytearray()
    for key, name in index():
        raw = gzip.decompress((folder / name).read_bytes())
        assert sha256(raw).hexdigest() == json.loads(manifest)["runs"][name]
        data = compact(json.loads(raw))
        assert encode(unpack(key, data)) == raw
        blocks.extend(struct.pack("<I", len(data)))
        blocks.extend(data)
    if DATA.exists():
        assert blocks == gzip.decompress(DATA.read_bytes()) and manifest == PIN.read_bytes()
    else:
        DATA.write_bytes(gzip.compress(blocks, compresslevel=9, mtime=0))
        PIN.write_bytes(manifest)
    print("Manifest", sha256(manifest).hexdigest())
    print("Decoded stream", sha256(blocks).hexdigest())


def journal():
    manifest = json.loads(PIN.read_bytes())
    blocks = gzip.decompress(DATA.read_bytes())
    assert len(manifest["runs"]) == 512
    pos = 0
    for key, name in index():
        (length,) = struct.unpack_from("<I", blocks, pos)
        pos += 4
        item = unpack(key, blocks[pos : pos + length])
        pos += length
        assert sha256(encode(item)).hexdigest() == manifest["runs"][name]
        yield item
    assert pos == len(blocks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    extract(Path(sys.argv[1]))
