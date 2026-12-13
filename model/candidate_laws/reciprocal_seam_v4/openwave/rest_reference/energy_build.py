"""Build a compact, address-preserving Level 202 overlay from the LDC byte pages."""

import argparse
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from ..row_02.guide import MOUNT
from . import contact_coverage as contacts
from .eligible import HERE, BASE, N, PIN, require
from .energy_index import profile, statistics

CHUNK = 250_000


def authenticate(p, record):
    require(p.stat().st_size == record["bytes"], p.name)
    with p.open("rb") as src:
        require(file_digest(src, "sha256").hexdigest() == record["sha256"], p.name)


def pages(data, group):
    result = np.empty(group["count"], np.uint32)
    pos = 0
    for offset, size, n, digest in group["pages"]:
        blob = data[offset : offset + size]
        require(sha256(blob).hexdigest() == digest, "page digest")
        raw = np.frombuffer(gzip.decompress(blob), "u1").reshape(4, n)
        delta = raw.T.copy().view("<u4").ravel()
        result[pos : pos + n] = np.cumsum(delta, dtype=np.uint32)
        pos += n
    require(pos == len(result) and result[-1] < 3 * N, "page count or range")
    require(result[1:] > result[:-1], "out of order")
    return result


def material(path):
    raw = (BASE / "receipts/level202-r13952/manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == PIN, "manifest")
    files = json.loads(raw)["files"]
    for name, dtype in (
        ("keys.u64", "<u8"),
        ("neighbors.u32", "<u4"),
        ("reverse.u8", "u1"),
        ("core-mask.u8", "u1"),
    ):
        authenticate(path / name, files["level202-r13952/material/" + name])
        yield np.memmap(path / name, dtype, mode="r")


def walk(start, graph, reverse, core):
    """Return the least directed slot around the face and its reporting status."""
    code = least = start
    closed = np.zeros(len(start), bool)
    valid = core[start // 3] == 1
    for j in range(1, 7):
        p, t = graph[code], reverse[code]
        require((p < len(core)) & (t < 3), "short native buffer")
        opposite = 3 * p + t
        require(
            (graph[opposite] == code // 3) & (reverse[opposite] == code % 3),
            "reciprocity",
        )
        valid &= core[p] == 1
        code = 3 * p + (t + 1) % 3
        least = np.minimum(least, code)
        closed |= code == start
        if j < 5:
            require(~closed, "short face")
    require(closed, "unclosed face")
    return least, valid


def components(left, right):
    """The least strict slot is the anchor. Join every pair sharing a face."""
    n = len(left)
    require(left != right, "duplicate sides")
    faces = np.concatenate((left, right))
    order = np.argsort(faces, kind="stable")
    ids = faces[order]
    same = np.flatnonzero(ids[1:] == ids[:-1])
    i, j = order[same] % n, order[same + 1] % n
    root = np.arange(n, dtype=np.int32)
    for _ in range(32):
        low = np.minimum(root[i], root[j])
        np.minimum.at(root, i, low)
        np.minimum.at(root, j, low)
        if np.all(root[i] == root[j]):
            require(root[root] == root, "component labels")
            return root
    raise ValueError("unexpected component diameter")


def strict_edges(directory, work, graph, rev, core):
    raw = (work / "contacts.bin").read_bytes()
    parts = []
    for d in (-3, 0, 3):
        key = "strict/" + str(d)
        parts.append(2 * pages(raw, directory["groups"][key]) + int(d != 0))
    z = np.concatenate(parts)
    z.sort()
    codes, moved = z >> 1, (z & 1).astype("u1")
    del z, parts, raw
    n = len(codes)
    left, right, opposite = (np.empty_like(codes) for _ in range(3))
    covered = np.zeros(n, bool)
    for start in range(0, n, CHUNK):
        r = slice(start, start + CHUNK)
        a = codes[r]
        b = opposite[r] = 3 * graph[a] + rev[a]
        require(
            (a // 3 < b // 3) & (core[a // 3] == 1) & (core[b // 3] == 1), "strict ends"
        )
        left[r], ok = walk(a, graph, rev, core)
        right[r], ok2 = walk(b, graph, rev, core)
        covered[r] = ok & ok2
    root = components(left, right)
    size = np.bincount(root, minlength=n)
    good = size > 0
    good[root[~covered]] = False
    require(size[good].sum() == 12_498_174, "reconstructed seam count")
    return codes, opposite, moved, root, size, good


def masks(root, size, moved, good):
    """Bit j belongs to the j-th member in increasing native slot order."""
    order = np.argsort(root, kind="stable")
    starts = np.cumsum(size) - size
    rank = np.empty(len(root), dtype="u1")
    require(size[good] <= 7, "unpublished footprint size")
    rank[order] = np.arange(len(root)) - starts[root[order]]
    mask = np.zeros(len(root), dtype="u1")
    np.bitwise_or.at(mask, root, moved << rank)
    return mask, rank


def append(out, blob):
    info = dict(byte_offset=len(out), bytes=len(blob), sha256=sha256(blob).hexdigest())
    out.extend(blob)
    return info


def shapes(directory, work, edges, out):
    codes, _, moved, root, size, good = edges
    raw = (work / "footprints.bin").read_bytes()
    mask, rank = masks(root, size, moved, good)
    encode = np.zeros(len(root), np.uint32)
    table = {}
    pop = np.array([x.bit_count() for x in range(256)], dtype="u1")
    for cl in directory["classes"]:
        idx, width, n = cl["id"], cl["size"], cl["count"]
        require(0 < idx < 256 and n < 2**24, "address too large")
        anchors = pages(raw, cl)
        k = np.searchsorted(codes, anchors)
        require(
            (codes[k] == anchors) & good[k] & (size[k] == width) & (encode[k] == 0),
            "anchor",
        )
        encode[k] = (idx << 24) + np.arange(1, n + 1, dtype=np.uint32)
        bits = ((mask[k, None] >> np.arange(width, dtype="u1")) & 1).ravel()
        packed = np.packbits(bits, bitorder="little").tobytes()
        counts = np.bincount(pop[mask[k]], minlength=width + 1)
        require(bits.sum() == cl["moving"] and width * n == cl["seams"], "class totals")
        table[f"shape/{idx}"] = dict(
            count=n,
            size=width,
            shape=cl["shape"],
            code=cl["code"],
            by_moved=counts.tolist(),
            **append(out, packed),
        )
    require((encode > 0) == good, "missing shape")
    return table, encode[root], rank


def releases(work, keys, graph, directory, edges, link, rank, out):
    codes, other, moved, *_ = edges
    holders = np.concatenate((codes // 3, other // 3))
    order = np.argsort(holders, kind="stable")
    holders = holders[order]
    require(holders[1:] > holders[:-1], "duplicate strict holder")
    e = json.loads((HERE / "eligible.json").read_bytes())
    spec = e["issuer_index"]
    authenticate(work / "eligible.bin", spec)
    issuers = (work / "eligible.bin").read_bytes()
    arrivals = json.loads((HERE / "arrivals.json").read_bytes())
    tags = (work / "arrivals.bin").read_bytes()
    require(
        arrivals["issuer_index_sha256"] == spec["sha256"]
        and sha256(tags).hexdigest() == arrivals["binary_sha256"],
        "arrival order",
    )
    tags = np.frombuffer(tags, "<i4").reshape(-1, 3)
    raw = (work / "contacts.bin").read_bytes()
    gates = {
        q: pages(raw, directory["groups"][f"formed_to_third/{-q}"]) for q in (-3, 0)
    }
    beat = json.loads((HERE / "beat.json").read_bytes())
    h = json.loads((BASE / "long_13952.json").read_bytes())
    floor = json.loads((BASE / "../row_02/launch_floor.json").read_bytes())
    require(
        e["manifest_sha256"] == h["manifest_sha256"] == floor["manifest_sha256"] == PIN,
        "release",
    )
    table = {}
    matched = 0
    for i, group in enumerate(spec["groups"]):
        n, j = group["count"], group["byte_offset"]
        part = issuers[j : j + 4 * n]
        require(sha256(part).hexdigest() == group["sha256"], "issuer digest")
        a = np.frombuffer(part, "<u4")
        require(a[1:] > a[:-1], "issuer order")
        pos = np.searchsorted(holders, a)
        require(holders[pos] == a, "missing strict issuer")
        member = order[pos] % len(codes)
        panels = group["panels"]
        change = h["panels"][panels[0]]["write_AH"]
        require(moved[member] == int(change != 0), "strict outcome")
        gate = gates[h["panels"][panels[0]]["charge_A"]]
        slot = np.searchsorted(gate, 3 * a)
        require(gate[slot] // 3 == a, "issuer gate")
        b = graph[gate[slot]]
        old = codes[member] // 3
        partner_row = np.where(old == a, other[member] // 3, old)
        require((b != a) & (b != partner_row), "bad third receiver")
        ticks = tags[j // 4 : j // 4 + n]
        rows = np.column_stack(
            (
                keys[a],
                link[member],
                np.where(link[member], rank[member] + 1, 0),
                keys[partner_row],
                keys[b],
                ticks.view("<u4"),
            )
        ).astype("<u4")
        for sample in h["examples"]:
            if sample["panels"] != panels:
                continue
            owner, partner = sample["owners"][:2]
            k = np.searchsorted(rows[:, 0], owner)
            t = member[k]
            require(
                rows[k, [0, 3, 4]].tolist() == sample["owners"]
                and {int(keys[codes[t] // 3]), int(keys[other[t] // 3])}
                == {owner, partner},
                "example",
            )
            matched += 1
        conditions = {}
        for panel in panels:
            result = floor["panels"][panel]
            require(
                result["matches"] and h["panels"][panel]["write_AH"] == change, "panel"
            )
            conditions[panel] = dict(
                gate_reference=h["panels"][panel]["gate_reference"],
                stationary_gap=beat["panels"][panel]["gap"],
                location_only_lower=result["location_only"],
                minimum_mean_interval=result["minimum"],
            )
        table[f"release/{i}"] = dict(
            count=n,
            write_AH=change,
            without_complete_shape=int(np.count_nonzero(rows[:, 1] == 0)),
            panels=conditions,
            **append(out, rows.tobytes()),
        )
    require(matched == len(h["examples"]) == 39, "historical examples")
    return table


def build(directory_path, work, material_path):
    contacts.verify(directory_path)
    d = json.loads(directory_path.read_bytes())
    for name in ("contacts", "footprints"):
        authenticate(work / (name + ".bin"), d[name])
    keys, graph, rev, core = material(material_path)
    require(
        len(keys) == N and keys[-1] < 2**32 and np.all(keys[1:] > keys[:-1]),
        "native order",
    )
    print("Verified inputs", flush=True)
    edges = strict_edges(d, work, graph, rev, core)
    print("Joined strict seams", flush=True)
    out = bytearray()
    groups, link, rank = shapes(d, work, edges, out)
    print("Matched all footprint anchors", flush=True)
    groups.update(releases(work, keys, graph, d, edges, link, rank, out))
    meta = dict(
        release="20261203-electric-seams-v1",
        run="level202-r13952",
        manifest_sha256=PIN,
        directory_sha256=contacts.DIGEST,
        units=dict(
            pair="radians per continuing visit", release="radians per two-count sweep"
        ),
        scope="Predictions on fresh isolated copies. Shape values sum separate tests. No interacting total or mass.",
        statistics=statistics(groups),
        profiles={f"{s}/{m}": profile(s, m) for s in range(1, 8) for m in range(s + 1)},
        files={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (
                HERE / "eligible.json",
                HERE.parent / "row_02/launch_floor.json",
                HERE / "formation_cost.json",
                HERE / "coherent_cost.json",
                HERE / "arrivals.json",
                HERE / "beat.json",
            )
        },
        bytes=len(out),
        sha256=sha256(out).hexdigest(),
        groups=groups,
        absolute_rest_energy=None,
        species=None,
    )
    return meta, out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--material", type=Path, default=MOUNT / "material")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    meta, blob = build(args.directory, args.work, args.material)
    path = HERE / "energy_index.bin"
    receipt = HERE / "energy_index.json"
    if args.write:
        path.write_bytes(blob)
        receipt.write_text(json.dumps(meta, indent=2) + "\n")
    require(
        blob == path.read_bytes() and meta == json.loads(receipt.read_bytes()),
        "different overlay",
    )
    print(meta["sha256"])
