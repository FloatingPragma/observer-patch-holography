"""Close the extra receiver faces and verify them against the mounted survey."""

import argparse
import json
from hashlib import sha256

from . import beacon_source as src

FILE = src.HERE / "beacon_panel.json"
PORTS = [("P", 0), ("P", 2), ("P", 8), ("H", 0), ("H", 2), ("R", 1), ("R", 3)]


def make(mounted=False):
    survey = src.read()
    cached = src.chart()
    read = src.fork.mounted() if mounted else cached

    def other(d):
        i, p = d
        j, on = read(i)[p]
        q = src.fork.OTHER[p]
        assert read(j)[q] == (i, on)
        return j, q

    faces = []
    where = {}
    taps = [(src.NAMES[l], k) for l, k in PORTS]
    stations = {src.NAMES[l] for l in src.LABELS}
    for i, d in enumerate(taps):
        assert read(d[0])[d[1]][1]
        if i >= 3:
            assert {d[0], other(d)[0]}.isdisjoint(stations)
        for v in (d, other(d)):
            if v not in where:
                face = src.fork.cells(read, v)
                assert not set(where) & face
                where.update(dict.fromkeys(face, len(faces)))
                faces.append(face)
    n = len(faces)
    assert n == 8
    lap = [[0] * n for _ in faces]
    owners = set()
    for d, i in where.items():
        v = other(d)
        owners.update([d[0], v[0]])
        j = where.get(v)
        if i != j:
            assert read(d[0])[d[1]][1]
            lap[i][i] += 1
            if j is not None:
                lap[i][j] -= 1
    assert lap == [list(row) for row in zip(*lap, strict=True)]
    for i in owners:
        assert read(i) == cached(i)
    buf = json.dumps({i: sorted(read(i).items()) for i in sorted(owners)}).encode()
    return {
        "manifest_sha256": survey["manifest_sha256"],
        "registration_sha256": src.digest(src.FILE),
        "source_pins": survey["source_pins"],
        "owners": len(owners),
        "ports_sha256": sha256(buf).hexdigest(),
        "ports": [list(t) for t in PORTS],
        "pairs": [[where[d], where[other(d)]] for d in taps],
        "areas": [len(t) // 6 for t in faces],
        "laplacian": lap,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    if cli.parse_args().verify:
        assert make(True) == make() == json.loads(FILE.read_bytes())
    else:
        print(json.dumps(make(), indent=1))
