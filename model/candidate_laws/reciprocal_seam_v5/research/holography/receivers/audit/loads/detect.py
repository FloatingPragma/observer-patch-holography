"""Recover one fair placement per selected star using public incoming load records."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from struct import pack

import numpy as np

HERE = Path(__file__).resolve().parent
PINS = HERE.parents[4] / "cloud/receipts"
PIN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"


def stars(links, order, opening):
    seen = set()
    for w, row in enumerate(order):
        if len(row) < 2 or opening[w] not in (0, 2):
            continue
        peers = {int(links[w, s]) for s in row}
        assert len(peers) == len(row)
        if all(opening[x] == 1 for x in peers) and not peers.intersection(seen):
            seen.update(peers)
            yield w


def detect(links, order, pairs):
    """Input is limited to links, ordered service slots and ordered incoming loads."""
    opening = [int(pairs[x, row[0], 0]) if row else None for x, row in enumerate(order)]
    used = set()
    found = []
    for w in stars(links, order, opening):
        p = int(links[w, order[w][0]])
        stop = next(i for i, s in enumerate(order[p]) if links[p, s] == w)
        k = next(
            i
            for i, s in enumerate(order[p][: stop + 1])
            if abs(int(pairs[p, s, 0]) - int(pairs[p, s, 1])) == 1
        )
        s = order[p][k]
        q = int(links[p, s])
        assert int(pairs[p, s, 0]) == 1 and (k == stop) == (q == w)
        edge = tuple(sorted((p, q)))
        assert edge not in used
        used.add(edge)
        r, t = (w, order[w][0]) if k == stop else (p, s)
        u = order[r][order[r].index(t) + 1]
        x, y = map(int, pairs[r, t])
        newer = int(pairs[r, u, 0])
        assert newer in (x, y)
        found.append(
            {
                "centre": w,
                "peer": p,
                "other": q,
                "tie_slot": s,
                "reader": r,
                "next_slot": u,
                "before": [x, y],
                "after": newer,
                "exchanged": newer == y,
            }
        )
    return found


def read(folder, level, keys):
    run = f"level{level}"
    raw = (PINS / "campaign.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    digest = json.loads(raw)["runs"][run]["sha256"]
    raw = (folder / run / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == digest
    doc = json.loads(raw)
    assert doc["seed"] == 2026120113 and doc["shot"] == 0
    n = doc["owners"]

    def get(filename, dtype="u1"):
        path = f"{run}/material/{filename}"
        evidence = doc["files"][path]
        b = (folder / path).read_bytes()
        assert (
            evidence["bytes"] == len(b) and evidence["sha256"] == sha256(b).hexdigest()
        )
        return np.frombuffer(b, dtype=dtype).reshape(n, -1)

    links = get("neighbors.u32", "<u4")
    rev = get("reverse.u8")
    rows = get("rows.u8")
    rank = rows[:, 8:14].view("<u2")
    order = [
        sorted(map(int, np.flatnonzero(a)), key=lambda i, a=a: int(a[i])) for a in rank
    ]
    assert all(len(set(map(int, a[a > 0]))) == len(a[a > 0]) for a in rank)
    assert np.array_equal(rank, rank[links, rev])
    assert np.array_equal(
        links[links, rev], np.broadcast_to(np.arange(n)[:, None], links.shape)
    )
    code = rows[:, 4:7]
    pairs = np.stack([code & 3, (code >> 2) & 3], axis=-1)
    assert np.array_equal(pairs, pairs[links, rev, ::-1])
    found = detect(links, order, pairs)
    # Only after detection, check openings, action tags, private bits and terminal controls.
    assert np.array_equal(rank > 0, code >> 4 != 3)
    assert all(rows[i, 0] == pairs[i, row[0], 0] for i, row in enumerate(order) if row)
    v = get("visits.u8")
    stock = np.array([0, 1, 1, 1, 1, 1, 2])
    broken = []
    invalid = 0
    for z in found:
        p, s, r, q = z["peer"], z["tie_slot"], z["reader"], z["other"]
        a, b = map(int, pairs[p, s])
        assert code[p, s] >> 4 == 2 and v[p, 8 + s] + v[q, 8 + rev[p, s]] == 1
        key = tuple(sorted((p, q)))
        draw = (
            sha256(
                b"reciprocal-seam-v5-odd\0"
                + pack("<4Q", doc["seed"], doc["shot"], *key)
            ).digest()[0]
            & 1
        )
        assert int(v[p, 8 + s]) == draw ^ (p > q)
        keys.add(key)
        out = (a + b) // 2 + int(v[p, 8 + s])
        assert out == stock[v[p, 5 + s]] and (out != a) == z["exchanged"]
        assert z["after"] == stock[v[r, 2 + z["next_slot"]]]
        tail = int(rows[r, 1])
        if tail != z["after"]:
            broken.append(z | {"terminal": tail})
            invalid += int(tail not in z["before"])
    exchange = sum(z["exchanged"] for z in found)
    return {
        "level": level,
        "manifest": digest,
        "selected": len(found),
        "distinct_ties": len({tuple(sorted([z["peer"], z["other"]])) for z in found}),
        "read_peer": sum(z["reader"] == z["peer"] for z in found),
        "read_centre": sum(z["reader"] == z["centre"] for z in found),
        "stay": len(found) - exchange,
        "exchange": exchange,
        "terminal_wrong_bit": len(broken) - invalid,
        "terminal_impossible": invalid,
        "example": found[0] if found else None,
        "wrong_bit_example": next(
            (z for z in broken if z["terminal"] in z["before"]), None
        ),
        "impossible_example": next(
            (z for z in broken if z["terminal"] not in z["before"]), None
        ),
        "decisions_sha256": sha256(
            json.dumps(found, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
    }


def archive(folder):
    keys = set()
    levels = [read(folder, level, keys) for level in range(1, 5)]
    return {
        "campaign_sha256": PIN,
        "distinct_odd_hash_inputs": len(keys),
        "levels": levels,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("observations", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    text = json.dumps(archive(args.observations), indent=2) + "\n"
    if args.check:
        assert text == (HERE / "result.json").read_text()
        print("Verified all four spheres.")
    else:
        print(text, end="")
