"""Read only paired debits and three face statistics. Forecast separate moving bills."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from model.candidate_laws.duet.openwave import green
from model.candidate_laws.duet.openwave.writer import check

from . import loops, release

RAW = "31350c2197bff9e9a4c75e808e212a35a0cd663248dd2074db0949da49aa7c31"
RECEIPT = Path(__file__).with_suffix(".json")


def operators():
    (_, D, _), _, C, _ = release.setup()
    _, _, d = check.layout()
    r = [F(x) for x in green.verify()["normalized_reciprocal"]]
    assert all((30 * x).denominator == 1 for x in r)
    G = -np.array([int(30 * x) for x in r], dtype=int)[d]
    weights = loops.verify()["numerator"]
    identity = np.eye(12, dtype=int)
    A = 5 * identity - C.T @ C
    a, b, c = weights
    K = a * identity + b * A + c * A @ A
    assert np.array_equal(D @ D.T @ G, 60 * np.eye(20, dtype=int) - 3)
    assert (D @ C == 0).all() and (C.sum(axis=1) == 0).all()
    assert np.array_equal(C.T @ C @ K, 120 * identity - 10)
    assert np.array_equal(K, 16 * identity + (3 * identity + A) @ (3 * identity + A))
    assert np.array_equal(2 * D.T @ G @ D + C @ K @ C.T, 120 * np.eye(30, dtype=int))
    return D, C, A, G, K, weights


def read(rows, A, weights):
    # The detector gets the summed bill and the last reported circulation
    # at each face. It receives no addresses of the initial pairs or moves.
    last = {}
    net = 0
    for kind, k, _, _, bill, *answers in rows:
        net += bill
        if kind == 1:
            last[k] = answers[0]
    f = np.array([last[i] for i in range(12)])
    assert max(abs(f)) <= 2 and sum(f) == 0 and net % 2 == 0
    return decode(net // 2, loops.totals(f, A), weights)


def decode(debit, features, weights):
    correction = F(sum(a * b for a, b in zip(features, weights, strict=True)), 120)
    return dict(
        debit=debit,
        features=features,
        loops=str(correction),
        static=str(4 + debit - correction),
    )


def survey(rows, opening, D, C, G, K):
    # Independent prefix test. Recover directed motion from the offered
    # setting and existence of the receiving detectors, never the bill.
    graph = release.setup()[0]
    homes = [
        graph[0].pair.tolist(),
        [np.flatnonzero(abs(D) @ abs(v)).tolist() for v in C.T],
    ]
    homes.append(homes[0])
    ticks = [0] * 20
    versions = [0] * 20
    q = np.zeros(20, dtype=int)
    f = np.zeros(12, dtype=int)
    count = Counter(offers=len(rows))
    balances = Counter()
    quiet = set()
    certificates = [0] * 20
    witness = None
    recent = None
    stops = []
    for kind, k, choice, mask, bill, *answers in rows:
        actors = homes[kind][k]
        assert 0 <= mask < 1 << len(actors)
        complete = mask == (1 << len(actors)) - 1
        for j, i in enumerate(actors):
            versions[i] += 1
            ticks[i] += mask >> j & 1
        mark = 0
        expected = 0
        if not complete:
            count["waits"] += 1
        if kind == 1:
            assert len(answers) == 1
            if complete and abs(f[k]) > 2:
                count["releases"] += 1
                quiet.clear()
                after = f - int(np.sign(f[k])) * (C.T @ C[:, k])
                expected = (after @ K @ after - f @ K @ f) // 60
                assert expected == -2 * (2 * abs(f[k]) - 5)
                f = after
            assert answers == [f[k]]
        elif answers:
            assert kind == 0 and complete
            i, j = actors
            x, y = opening[[i, j]] + q[[i, j]]
            change = (x + y) // 2 + choice * ((x + y) % 2) - x
            assert abs(change) == 1
            strict = int(abs(x - y) == 2)
            assert len(answers) == 2 + 2 * strict
            if strict:
                mark = 1 << count["strict"]
                count["strict"] += 1
                quiet.clear()
                stops.append(
                    dict(
                        homes=actors,
                        ticks=[ticks[i], ticks[j]],
                        versions=[versions[i], versions[j]],
                    )
                )
            step = D[:, k] * change
            inc = C[k] * change
            # Work units multiplied by 120.
            static = 2 * ((2 * q + step) @ G @ step)
            active = 2 * ((2 * (opening - 1 + q) + step) @ G @ step)
            loop = (2 * f + inc) @ K @ inc
            expected, remainder = divmod(static + loop, 60)
            assert not remainder
            expected -= 4 * strict
            count["moves"] += 1
            count["active_misses"] += int(active != static)
            count["no_loop_misses"] += int(loop != 0)
            count["no_static_misses"] += int(static != 0)
            balances[int(expected)] += 1
            if recent is not None and witness is None:
                a, b, vu, step0, station = recent
                cross = 4 * step0 @ G @ step
                if (
                    cross
                    and len({a, b, i, j}) == 4
                    and vu == [versions[a], versions[b]]
                ):
                    witness = dict(
                        earlier=[a, b],
                        later=[i, j],
                        earlier_versions=vu,
                        later_versions=[versions[i], versions[j]],
                        static=str(F(int(station), 120)),
                        reordered=str(F(int(station + cross), 120)),
                    )
            recent = i, j, [versions[i], versions[j]], step, static
            q += step
            f += inc
        assert bill == expected
        if complete:
            for h in actors:
                mark |= certificates[h]
            for h in actors:
                certificates[h] = mark
        if kind == 1 and all(certificates[i] == 3 for i in actors) and abs(f[k]) <= 2:
            quiet.add(k)
    assert len(quiet) == 12 and count["strict"] == 2 and np.all(opening + q == 1)
    count["ready"] = sum(ticks)
    return count, balances, witness, stops


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    raw = gzip.decompress(release.ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == RAW
    D, C, A, G, K, weights = operators()
    counts = Counter()
    bills = Counter()
    decoded = []
    witness = None
    for i, (key, rows) in enumerate(zip(release.keys(), json.loads(raw), strict=True)):
        observed = read(rows, A, weights)
        p, flip, _ = key
        x, y = release.PROBES[p][:: 1 - 2 * flip]
        initial = np.ones(20, dtype=int)
        initial[[2, x]] = 2
        initial[[0, y]] = 0
        q = 1 - initial
        target = F(int(q @ G @ q), 60)
        assert F(observed["static"]) == target
        c, b, w, stops = survey(rows, initial, D, C, G, K)
        counts.update(c)
        bills.update(b)
        if w and not witness:
            witness = dict(run=i, **w)
        decoded.append(dict(**observed, stops=stops))
    result = []
    for i, (x, y) in enumerate(release.PROBES):
        block = decoded[6 * i : 6 * i + 6]
        plus, minus = block[0], block[3]
        estimate = (F(plus["static"]) - F(minus["static"])) / 4
        target = F(int(G[0, y] - G[0, x] - G[2, y] + G[2, x]), 60)
        assert target == estimate
        result.append(
            dict(
                probe=[x, y],
                plus=plus["static"],
                minus=minus["static"],
                cross=str(estimate),
            )
        )
    assert witness
    return dict(
        sha256=RAW,
        counts=dict(counts),
        bills={str(k): v for k, v in sorted(bills.items())},
        witness=witness,
        contrasts=result,
        trials=decoded,
    )


def verify():
    data = collect()
    assert data == json.loads(RECEIPT.read_text())
    return data


if __name__ == "__main__":
    data = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=1) + "\n")
    assert data == json.loads(RECEIPT.read_text())
    print({k: v for k, v in data.items() if k != "trials"})
    print([r["features"] for r in data["trials"]])
