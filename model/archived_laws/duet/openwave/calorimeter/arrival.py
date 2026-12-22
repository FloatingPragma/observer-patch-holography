"""Recover the hidden order from the free offer record and the final tag at 5."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from math import pi, log
from pathlib import Path

import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same

from . import flight

PIN = "2e11ab58e37bbd9ba11421fa0582d1fe26f2585b7e0d4ca46368a736b06e7c61"
RECEIPT = Path(__file__).with_suffix(".json")


@cache
def turn(k, s):
    matrix = law.pulse(k, s * pi / 6)
    assert max(abs(matrix[:3, 3:]).ravel()) < 1e-13
    return matrix[3:, 3:]


def predict(word):
    # Two possible starting rays. Only the free settings and transfers
    # are supplied to the receiver. Common scalar phases drop out.
    result = []
    incoherent = []
    for order in flight.WORDS:
        v = np.array([0, 1], complex)
        p = np.array([0, 1.0])
        for port, s in [
            (1 if n == 0 else 0, -1) for n in order for _ in range(2)
        ] + word:
            u = turn(port, s)
            v = u @ v
            p = (abs(u) ** 2) @ p
        result.append(float(abs(v[1]) ** 2))
        incoherent.append(float(p[1]))
    return np.array(result), np.array(incoherent)


@cache
def locations():
    mesh, _, cycles = flight.apparatus()[0]
    sites = [tuple(p) for p in mesh.pair.tolist()]
    faces = [
        tuple(sorted(set(i for k in np.flatnonzero(f) for i in sites[k])))
        for f in cycles.T
    ]
    return sites, faces, mesh.port.tolist()


def observe(rows, *, start=1, receiver=5, predictor=predict):
    # Start immediately after release. Take the terminal tag only after
    # forecasting both probabilities.
    sites, faces, ports = locations()
    current = start
    word = []
    ticks = Counter()
    transfers = waits = 0
    for index, row in enumerate(rows):
        kind, k, bit, mask, outcome = row[:5]
        homes = (faces if kind == 1 else sites)[k]
        answer = flight.OUT[outcome]
        assert (answer == "waiting") == (mask + 1 != 1 << len(homes))
        waits += int(answer == "waiting")
        for j, h in enumerate(homes):
            ticks[h] += (mask >> j) & 1
        if (
            kind != 0
            or current not in homes
            or answer in ("waiting", "insufficient_reserve")
        ):
            continue
        a, b = homes
        assert answer in ("strict", "odd")
        s = (2 * bit - 1) * (1 if current == a else -1)
        word.append((ports[k], s))
        if answer == "strict":
            assert homes == (start, receiver) and current == start
            assert index == len(rows) - 1
            p, q = predictor(word)
            y = int(row[8] == 4)
            return (
                p,
                q,
                predictor(word[-1:])[0],
                y,
                word,
                dict(
                    free=len(rows),
                    waits=waits,
                    departures=transfers,
                    turns=len(word),
                    **{f"tick_{start}": ticks[start], f"tick_{receiver}": ticks[receiver]},
                ),
            )
        if len(row) > 5:
            current = a + b - current
            transfers += 1
            assert s == -1
    raise AssertionError("Missing terminal comparison")


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    raw = gzip.decompress(flight.ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    books = json.loads(raw)
    assert len(books) == flight.N
    counts = Counter()
    groups = [Counter(), Counter()]
    gains = Counter()
    trials = []
    for i, (label, prep, rows, audit) in enumerate(books):
        assert label == int(np.random.default_rng([flight.SEED, i, 0]).integers(2))
        p, q, t, y, word, readings = observe(rows)
        assert abs(p[label] - audit) < 2e-11
        # The preparation and audit probability are used only for checking.
        legs = [r for r in prep if flight.OUT[r[4]] == "odd"]
        expected = [tuple(sorted((n, 1))) for n in flight.WORDS[label] for _ in (1, 2)]
        assert [locations()[0][r[1]] for r in legs] == expected
        assert all(ports in (0, 1) for ports in (locations()[2][r[1]] for r in legs))
        assert all(
            locations()[2][r[1]] == (1 if 0 in uv else 0)
            for r, uv in zip(legs, expected, strict=True)
        )
        counts.update(readings)
        counts["guided"] += len(prep)
        counts["detours"] += int(readings["departures"] > 0)
        hit, erased, last = (k if y else 1 - k for k in (p, q, t))
        assert abs(hit[1] - hit[0]) > 1e-10
        correct = int(hit[1] > hit[0]) == label
        groups[label].update(trials=1, tag4=y, correct=int(correct))
        counts["correct"] += int(correct)
        assert min(hit) > 0 and max(hit) < 1
        gains["over_hidden_coin"] += log(hit[label] / hit.mean())
        gains["over_dephased"] += log(hit[label] / erased[label])
        gains["over_final_only"] += log(hit[label] / last[label])
        trials.append(dict(arm=label, tag4=y, p=p.tolist(), **readings))
    assert gains["over_hidden_coin"] > log(100)
    return dict(
        pin=PIN,
        groups=[dict(g) for g in groups],
        totals=dict(counts),
        log_ratios=dict(gains),
        trials=trials,
    )


def verify():
    data = collect()
    assert same(data, json.loads(RECEIPT.read_text()))
    return data


if __name__ == "__main__":
    d = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(d, indent=1) + "\n")
    assert same(d, json.loads(RECEIPT.read_text()))
    print({k: v for k, v in d.items() if k != "trials"})
