"""Four retained Level 202 rows disprove the symmetric projection with own count."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...receivers import assess, glue, stream

BASE = Path(__file__).resolve().parent
WITNESS = BASE / "proof.json"
D = 3728
ROWS = {
    124118069: "b897325f06008e0e4e2511",
    124117254: "8894325f0800880e381110",
    93575063: "8412515d8a0e0c00501111",
    93575079: "9412515d900e0c00501111",
}


def position(x):
    a, b, c, d = map(int, x)
    i = 2 * a + b - 3 * c
    k = 2 * a + b - 3 * d
    return (i, 6 * b - i - k, k)


def local_tag(r, slot):
    p = int(slot == 0)
    return p ^ int(r + 1 - 2 * p > D - 3)


def tag(t):
    return local_tag(t[0], 0 if t[1] < t[0] else 1)


def symmetric_tag(t):
    r = t[0]
    k = sum(v < r for v in t[1:4])
    return int(k == 1 or (k == 3 and r > D - 2))


def counts(x):
    rel = np.asarray(x) - glue.ORIGINS
    return tuple(map(int, abs(rel).max(axis=1)))


def code(t):
    r, b = t[0], t[4]
    return 1 + b - t[5] + (1 + b - t[6]) // 2, r, b


def lift(t):
    s, r, b = code(t)
    lead = [np.array([int(v < r)]) for v in t[1:4]]
    v = glue.chart(np.array([r]), np.array([b]), lead, np.array([s]))
    return tuple(map(int, v[:, 0]))


def exceptions():
    doc = json.loads((stream.HERE / "four.json").read_text())
    assert doc["joined_sha256"] == assess.HASH
    extra = [
        r for r in doc["near_b"] if code(r["versions"])[0] != 2 or r["versions"][4] == 1
    ]
    assert len(extra) == 7
    return {lift(row["versions"]) for row in extra}


def inverse(z, j, t, bit=None):
    """Absolute projected numerator in sixths. Candidate generation is independent of the home key."""
    if sum(z) % 6:
        return []
    b = sum(z) // 6
    p = z[0] - b
    q = z[2] - b
    special = exceptions()
    rows = set(special)
    twice = [p + 3 * (b + e) for e in (-2, 0, 2)]
    twice.extend([2 * (6 - p), p + 3 * (D - 4)])
    for a in twice:
        if a % 2 == 0 and (a - p) % 3 == 0 and (a - q) % 3 == 0:
            rows.add((a // 2, b, (a - p) // 3, (a - q) // 3))
    result = []
    for x in sorted(rows):
        if position(x) != z:
            continue
        h = counts(x)
        if h[j] != t or (bit is not None and tag(h) != bit):
            continue
        if x not in special:
            s, r, f = code(h)
            if s != 2 or f < 2 or (r + f) % 2 or lift(h) != x:
                continue
        y = np.asarray(x) - glue.ORIGINS
        if list(y[:4].max(axis=1)) != list(h[:4]) or list(-y[4:].min(axis=1)) != list(
            h[4:]
        ):
            continue
        result.append(x)
    return result


def inspect(index, header):
    arr = np.frombuffer(bytes.fromhex(header), dtype=stream.ROW)
    row = assess.record(arr[0])
    t = row["versions"]
    s, _, _ = code(t)
    assert int(glue.signs(row["ports"][4], row["ports"][6])) == s
    assert tag(t) == local_tag(t[0], row["ports"][0])
    x = lift(t)
    assert counts(x) == tuple(t)
    z = position(x)
    for j, v in enumerate(t):
        assert inverse(z, j, v, tag(t)) == [x]
    return {
        "index": index,
        **row,
        "lift": x,
        "six_position": z,
        "bit": tag(t),
        "symmetric_bit": symmetric_tag(t),
    }


def verify():
    # All ordinary classes, up to translation of the fixed second coordinate.
    eligible = []
    for p, q in product(range(7), repeat=2):
        a, b = [[(mask >> k) & 1 for k in range(3)] for mask in (p, q)]
        diff = tuple(b[0] - b[i] - a[0] + a[i] for i in [1, 2])
        if diff[0] == diff[1] and diff[0] > 0 and diff[0] % 2 == 0:
            eligible.append([p, q])
    assert eligible == [[6, 1]]
    records = [inspect(i, z) for i, z in ROWS.items()]
    for left, right, targets in [
        (records[0], records[1], [1]),
        (records[2], records[3], [4, 5, 6]),
    ]:
        z = left["six_position"]
        assert right["symmetric_bit"] != left["symmetric_bit"]
        assert right["six_position"] == z and right["bit"] != left["bit"]
        assert [
            j for j in range(7) if left["versions"][j] == right["versions"][j]
        ] == targets
        for j in targets:
            assert inverse(z, j, left["versions"][j]) == [left["lift"], right["lift"]]
    assert records[2]["ports"] == records[3]["ports"]
    return {
        "manifest_sha256": stream.PIN,
        "joined_sha256": assess.HASH,
        "ordinary_compatible_masks": eligible,
        "exceptional": sorted(exceptions()),
        "witnesses": records,
    }


def check_rows(path):
    with path.open("rb") as f:
        for offset, value in ROWS.items():
            f.seek(offset * stream.ROW.itemsize)
            assert f.read(stream.ROW.itemsize).hex() == value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--joined", type=Path)
    parser.add_argument("--check", action="store_true")
    arg = parser.parse_args()
    if arg.joined:
        check_rows(arg.joined)
    text = json.dumps(verify(), indent=2) + "\n"
    if arg.check:
        assert text == WITNESS.read_text()
        print("The two aliases and their one-bit separations agree.")
    else:
        print(text, end="")
