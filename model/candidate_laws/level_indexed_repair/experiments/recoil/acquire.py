"""Issue every grant individually on a genuinely settled v0.1 bank."""

import argparse
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from read import analyze, read

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement, prepare
from continuation import advance_reserved, reserve


def local(bank, station, start=0):
    offset = bank.start[station]
    end = bank.credit[station] + bank.debit[station]
    return bank.tape[offset + start : offset + end]


def capture(z, grants, a, n):
    before = (z.credit + z.debit).copy()
    first = z.credit.copy()
    cuts = []
    for source in grants:
        advance_reserved(z, {source: 1})
        cuts.append((z.credit + z.debit - before)[:n].tolist())
    return dict(
        words=[local(z, u, int(before[u])).tobytes().hex() for u in range(n)],
        cuts=cuts,
        readerMarks={
            str(h): z.front[i, first[h] : z.credit[h]].tolist()
            for i, h in enumerate((0, a.bea))
        },
    )


def acquire():
    a = prepare(0, seed=1879)
    cold = Settlement(a).advance()
    n = int(a.active.sum())
    assert np.array_equal(np.flatnonzero(a.active), np.arange(n))
    ports = [u for u in range(n) if a.sink in a.near[u]]
    commission = json.loads((HERE / "source_calibration.json").read_bytes())
    doses = [row["dose"] for row in commission]
    plans = dict(
        boundary=ports,
        reversed=ports[::-1],
        source0=[0] * doses[0],
        source1=[1] * doses[1],
    )
    data = dict(
        seed=a.seed,
        coldFingerprint=cold.fingerprint(),
        protocolSHA256=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        sink=a.sink,
        near=a.near[:n].tolist(),
        intake=a.priority[:n].tolist(),
        coldCredits=cold.credit[:n].tolist(),
        coldWords=[local(cold, u).tobytes().hex() for u in range(n)],
        grants=plans,
        runs={},
    )
    for label, grants in plans.items():
        z = reserve(cold, Counter(grants))
        data["runs"][label] = capture(z, grants, a, n)
        assert np.array_equal(z.hand, cold.hand) and np.array_equal(
            z.stock[a.active], cold.stock[a.active]
        )
        assert all(
            np.array_equal(val, expected)
            for val, expected in zip((z.stock, z.hand, z.sent), z.expected, strict=True)
        )
    gate = analyze(data)["worked"]
    probes = {}
    controls = dict(blank=[], **plans, **{f"one-{u}": [u] for u in range(n)})
    for label, grants in controls.items():
        z = reserve(cold, Counter([*grants, gate]))
        for u in grants:
            advance_reserved(z, {u: 1})
        probes[label] = capture(z, [gate], a, n)
        assert all(
            np.array_equal(val, expected)
            for val, expected in zip((z.stock, z.hand, z.sent), z.expected, strict=True)
        )
    data["probes"] = probes
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire()
    raw = json.dumps(data, separators=(",", ":")).encode()
    result = json.dumps(read(data), indent=2) + "\n"
    if args.write:
        (HERE / "books.json.gz").write_bytes(gzip.compress(raw, mtime=0))
        (HERE / "results.json").write_text(result)
    else:
        assert gzip.decompress((HERE / "books.json.gz").read_bytes()) == raw
        assert (HERE / "results.json").read_text() == result
    print(read(data)["independentProbe"])
