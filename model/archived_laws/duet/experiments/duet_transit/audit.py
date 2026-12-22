"""Audit delivered answers and close every return payment before comparing forecasts."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import decode, walk
from model.candidate_laws.duet.experiments.duet_paid import read

BASE = Path(__file__).parent


def capture(graph, records):
    d = {5: 0}
    queue = [5]
    for h in queue:
        for i in graph[h]:
            if i not in d:
                d[i] = d[h] + 1
                queue.append(i)
    assert len(d) == 20
    waits = payments = 0
    for h, negative, rows in records:
        assert negative in (0, 1) and h in d and len(rows) == d[h]
        for kind, a, b, before, answers, after in rows:
            assert (
                kind == "transferred"
                and a == h
                and b == min(i for i in graph[h] if d[i] < d[h])
            )
            assert before == [1, 1, 6 + int(a < b), 6 + int(b < a), 0]
            assert after == [1, 1, 6 + int(a > b), 6 + int(b > a), 0]
            read.approved(answers)
            waits += len(answers) - 1
            payments += 1
            h = b
        assert h == 5
    return payments, waits


def report():
    raw = gzip.decompress((BASE / "flights.json.gz").read_bytes())
    packed = gzip.decompress((BASE / "marks.bin.gz").read_bytes())
    proof = walk.report()
    read.compare(proof, json.loads((BASE / "map.json").read_bytes()))
    graph = tuple(map(tuple, proof["neighbours"]))
    rows = json.loads(raw)
    cases = list(product((0, 4, 8), (256, 1536), (24, 192))) + list(
        product((0, 4, 8), (256, 1536), (0,))
    )
    panels = []
    sums = np.zeros(4, dtype=np.int64)
    position = payments = waits = controls = 0
    for case, (s, t, m, digest, records) in zip(cases, rows, strict=True):
        assert (s, t, m) == case and len(records) == (2048 if m else 64)
        n, w = capture(graph, records)
        payments += n
        waits += w
        size = 2 * len(records) * 20 * m // 8
        chunk = packed[position : position + size]
        position += size
        assert sha256(chunk).hexdigest() == digest
        if not m:
            assert all(rec == [5, 0, []] for rec in records)
            controls += len(records)
            continue
        pairs = np.unpackbits(np.frombuffer(chunk, dtype="u1")).reshape(
            len(records), 2, 20, m
        )
        rest, moving = pairs.sum(axis=3, dtype=np.int64).transpose(1, 0, 2)
        sums += decode.sums(rest, moving, m)
        panels.append(
            decode.evaluate(
                graph, s, t, m, rest, moving, [(h, sign) for h, sign, _ in records]
            )
        )
    assert position == len(packed)
    return dict(
        flights_sha256=sha256(raw).hexdigest(),
        marks_sha256=sha256(packed).hexdigest(),
        walks_sha256=proof["sha256"],
        payments=payments,
        waits=waits,
        controls=controls,
        work=decode.weight(*map(int, sums)),
        panels=panels,
    )


def save():
    if not __debug__:
        raise RuntimeError("Enable audit checks")
    result = report()
    walk.save_result(BASE / "results.json", result)
    print(result["work"])
    print(result["payments"], result["waits"], result["controls"])
    for p in result["panels"]:
        e = p["echo"]
        print(
            p["split"],
            p["steps"],
            p["per_home"],
            "halves",
            np.round(p["work"]["halves"], 3),
            "echo",
            e["returned"],
            np.round(list(e["forecasts"].values()), 4),
            "gain",
            np.round([e["conditional_gain"], *p["forward"].values()], 2),
        )
    for label in ("marks", "forward"):
        keys = set.intersection(*(set(p[label]) for p in result["panels"]))
        print(
            label, {k: sum(p[label][k] for p in result["panels"]) for k in sorted(keys)}
        )
    print(
        {
            k: sum(p["echo"][k] for p in result["panels"])
            for k in ("conditional_gain", "versus_collapse")
        }
    )


if __name__ == "__main__":
    save()
