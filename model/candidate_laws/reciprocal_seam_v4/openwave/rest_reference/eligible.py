"""Exhaustive issuer index for the sharp two-link releases at radius 13,952.

The compact arrays are made by LDC science/reciprocal_seam_v4/compact.py.
Record types are read directly, independently of the footprint selection.
"""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
BASE = HERE.parent / "slice202"
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
N = 296040529
FIELDS = (
    ("keys.u32", "<u4", 1),
    ("core-mask.u8", "u1", 1),
    ("compact.u8", "u1", 18),
    ("neighbors.u32", "<u4", 3),
    ("reverse.u8", "u1", 3),
    ("electric.i8", "i1", 8),
)


def require(ok, what):
    if not np.all(ok):
        raise ValueError(what)


def inputs(work):
    require(
        (work / "verified").read_text().strip() == PIN, "verified projection required"
    )
    for name, dtype, width in FIELDS:
        file = work / name
        require(file.stat().st_size == N * width * np.dtype(dtype).itemsize, name)
        yield np.memmap(file, dtype, "r", shape=(N, width) if width > 1 else (N,))


def classify(load, charge, gate):
    # Quiet B is vacant throughout. The low two bits are A immediately before A–B.
    require(
        ((load == 0) | (load == 2)) & ((charge == 0) | (charge == -3)),
        "invalid strict pair",
    )
    require(
        (gate == 1) | ((gate == 0) & (load == 0)), "impossible order or non-vacant B"
    )
    return np.where(
        gate == 0,
        np.where(charge == -3, 0, 2),
        np.where(
            load == 2, np.where(charge == -3, 6, 8), np.where(charge == -3, 10, 4)
        ),
    )


def validate(data, a):
    keys, core, r, g, v, e = data
    s, t = r[a, 3], r[a, 11]
    require((s < 3) & (t < 3) & (s != t) & (r[a, 2] == 2) & (r[a, 10] == 1), "issuer")
    h, b = g[a, s], g[a, t]
    require(
        (h < len(r)) & (b < len(r)) & (h != b) & (a != b) & (a != h),
        "distinct neighbours",
    )
    u, w = v[a, s], v[a, t]
    require((u < 3) & (w < 3), "reverse slots")
    for y, i, j in ((h, s, u), (b, t, w)):
        require((g[y, j] == a) & (v[y, j] == i), "reciprocal contacts")
    require(
        (keys[a] < keys[h]) & (keys[a] != keys[b]) & (keys[b] != keys[h]),
        "address order",
    )
    for y in (a, h, b):
        require((core[y] == 1) & (r[y, 7] == 1), "core or boundary certificate")
    require(
        (r[h, 2] == 2)
        & (r[h, 3] == u)
        & (r[a, 1] == 1)
        & (r[h, 1] == 1)
        & (r[a, 0] + r[h, 0] == 2)
        & (r[b, 0] == 0)
        & (r[b, 1] == 0)
        & (r[b, 2] == 0),
        "reservoir loads",
    )
    for x, y, i in ((a, h, s), (h, a, u)):
        require(
            (r[x, 4 + i] == 16 + r[x, 0] + 4 * r[y, 0])
            & (e[x, 5] == np.where(r[x, 0] == 2, -3, 0))
            & (e[x, i] == e[x, 6] - e[x, 5]),
            "strict release",
        )
    rank = r[a, 8].astype(int) + 256 * r[a, 9].astype(int)
    require(
        (rank > 0) & (rank < 65535) & (r[a, 8] == r[h, 8]) & (r[a, 9] == r[h, 9]),
        "strict rank",
    )
    gate = r[a, 4 + t]
    m = classify(r[a, 0], e[a, 6], gate)
    require(
        (r[b, 4 + w] == gate * 4)
        & ((gate != 1) | (rank < 65535))
        & ((gate != 0) | (rank > 1)),
        "quiet copies or rank",
    )
    require(
        (e[a, s] == -e[h, u])
        & (e[h, 6] + e[a, 6] == -3)
        & (e[a, t] == 0)
        & (e[b, w] == 0)
        & (e[b, 5] == 0)
        & (e[b, 6] == 0),
        "charge copies",
    )
    byte = 16 + 2 * (r[a, 14] & 1) + (r[a, 15] & 1)
    require(
        (r[a, 14] < 4)
        & (r[a, 15] < 4)
        & ((r[a, 13] & 3) < 3)
        & ((r[a, 13] >> 2) < 3)
        & (r[a, 16] == t)
        & (r[b, 16] == w)
        & (r[b, 10] != 1)
        & (r[a, 17] == byte)
        & (r[b, 17] == byte),
        "material booking",
    )
    require(
        (e[a, 7] == t)
        & (e[b, 7] == w)
        & (e[a, 3] == -e[a, 6])
        & (e[b, 3] == e[a, 6])
        & (e[a, 4] == 0)
        & (e[b, 4] == 0),
        "electric booking",
    )
    return m


def example(data, i):
    keys, _, r, g, v, e = data
    s, t = map(int, (r[i, 3], r[i, 11]))
    ids = [int(i), int(g[i, s]), int(g[i, t])]
    return dict(
        rows=ids,
        owners=keys[ids].tolist(),
        loads=r[ids, 0].tolist(),
        settled_charges=e[ids, 6].tolist(),
        strict_slots=[s, int(v[i, s])],
        gate_slots=[t, int(v[i, t])],
        strict_rank=int(r[i, 8]) + 256 * int(r[i, 9]),
        strict_write=int(e[i, s]),
        gate_byte=int(r[i, 4 + t]),
        booked=e[ids[::2], 3].tolist(),
        incoming=int(r[i, 17]),
    )


def scan(data):
    _, core, r, g, _, _ = data
    c = Counter()
    batches = []
    for start in range(0, len(r), 1 << 20):
        region = slice(start, start + (1 << 20))
        a = (
            np.flatnonzero(
                (core[region] == 1) & (r[region, 2] == 2) & (r[region, 10] == 1)
            )
            + start
        )
        c["formed_core_issuers"] += len(a)
        s, t = r[a, 3], r[a, 11]
        require((s < 3) & (t < 3), "issuer slots")
        h, b = g[a, s], g[a, t]
        require((h < len(r)) & (b < len(r)), "missing neighbour")
        core_b = core[b] == 1
        third = core_b & (s != t)
        c["outside_receiver"] += int((~core_b).sum())
        c["core_original_partner"] += int((core_b & (s == t)).sum())
        c["third_with_H_outside"] += int((third & (core[h] == 0)).sum())
        keep = third & (core[h] == 1)
        c["all_three_core"] += int(keep.sum())
        for k in range(3):
            c[f"settled_B_{k}"] += int((keep & (r[b, 1] == k)).sum())
        require((~keep) | (r[b, 1] <= 2), "receiver load")
        a = a[keep & (r[b, 1] == 0)]
        m = validate(data, a)
        batches.append((a.astype("<u4"), m))
    return dict(c), [
        np.concatenate([a[m == j] for a, m in batches]) for j in range(0, 12, 2)
    ]


def read(work, export=None):
    data = tuple(inputs(work))
    keys, _, r, g, _, e = data
    counts, groups = scan(data)
    raw = (BASE / "long_13952.json").read_bytes()
    source = json.loads(raw)
    census = (BASE / "census_13952.json").read_bytes()
    prior = json.loads(census)
    require(prior["manifest_sha256"] == source["manifest_sha256"] == PIN, "source")
    require(
        counts["all_three_core"] == prior["counts"]["third_receipts"],
        "all-core comparison",
    )
    groups_meta = []
    payload = bytearray()
    for j, group in enumerate(groups):
        names = [f"panel_{2 * j + d:02d}" for d in (0, 1)]
        t = source["panels"][names[0]]
        require(len(group) > 0 and np.all(group[1:] > group[:-1]), "sorted group")
        require(
            (t["charge_A"] == e[group, 6])
            & (t["write_AH"] == e[group, r[group, 3]])
            & (t["birth_first"] == (r[group, 4 + r[group, 11]] == 1)),
            "template",
        )
        b = group.astype("<u4").tobytes()
        groups_meta.append(
            dict(
                panels=names,
                count=len(group),
                byte_offset=len(payload),
                sha256=sha256(b).hexdigest(),
                example=example(data, group[0]),
            )
        )
        payload.extend(b)
    for row in source["examples"]:
        a = keys.searchsorted(row["owners"][0])
        m = int(row["panels"][0][-2:])
        info = example(data, a)
        require(
            info["owners"] == row["owners"]
            and info["strict_rank"] == row["priority"][0]
            and row["priority"][0] != row["priority"][1]
            and (info["gate_byte"] == 1) == (row["priority"][0] < row["priority"][1])
            and info["booked"] == row["booked"]
            and a in groups[m // 2],
            "source anchor",
        )
    require(len(payload) == 4 * counts["settled_B_0"], "total issuer coverage")
    if export:
        export.write_bytes(payload)
    return dict(
        schema="oph.v4.sharp-triples.v1",
        release=prior["release"],
        run=prior["run"],
        manifest_sha256=PIN,
        source_sha256=sha256(raw).hexdigest(),
        census_sha256=sha256(census).hexdigest(),
        counts=counts,
        anchors_verified=len(source["examples"]),
        issuer_index=dict(
            dtype="<u4",
            bytes=len(payload),
            sha256=sha256(payload).hexdigest(),
            groups=groups_meta,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--export", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = read(args.work, args.export)
    out = HERE / "eligible.json"
    if args.write:
        out.write_text(json.dumps(result, indent=2) + "\n")
    require(result == json.loads(out.read_bytes()), "receipt")
    print(result["counts"])
