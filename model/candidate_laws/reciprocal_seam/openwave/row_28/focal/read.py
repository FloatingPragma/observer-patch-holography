"""Complete local first-response timing on four holders of the original ring."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.clock_ring import (
    measure as ring,
)

HERE = Path(__file__).resolve().parent
NAMES = "ABCP"
TARGET = [0, 1, 2, 5]
SIDE = [1, 1, 1, 0]
GAINS = [2, 3, 5, 7]


def rank(m):
    if m[0][0] * m[1][1] != m[0][1] * m[1][0]:
        return 2
    return int(any(any(row) for row in m))


def score(m, a, b):
    return m[0][0] + b * m[0][1] + a * m[1][0] + a * b * m[1][1]


def result():
    src = ring.HERE / "readings.json"
    rec = json.loads(src.read_bytes())
    owners, edges, cols, n, ports = ring.aperture()
    assert ring.digest(ring.survey.HERE / "ports.json") == rec["survey_sha256"]
    original = [rec["ports"][i] for i in TARGET]
    sites = [edges[k][s] for k, s in zip(original, SIDE, strict=True)]
    banks = [
        [k] + [j for j in ports if j != k and v in edges[j]]
        for k, v in zip(original, sites, strict=True)
    ]
    assert all(len(bank) == 3 for bank in banks)
    banks[2][1:] = reversed(banks[2][1:])
    assert len(set().union(*(set(edges[i]) for b in banks for i in b[:2]))) == 12
    assert len(set().union(*(set(b) for b in banks))) == 12
    assert sites[0] == ring.survey.START
    # Three separate commissioned local swaps per station, each with both signs.
    for bank in banks:
        for j in bank:
            for side in (0, 1):
                ring.prepare(owners, [edges[j]], side)
    logs, engine = ring.transfer(edges, cols, n, [j for bank in banks for j in bank])
    assert engine == rec["engine_sha256"]
    records = {}
    for i, j in combinations(range(4), 2):

        def at(t):
            def sign(a, k):
                return 1 if edges[k][0] == sites[a] else -1

            m = [
                [
                    sign(i, source_edge) * sign(j, k) * logs[source_edge][k][t]
                    for k in banks[j]
                ]
                for source_edge in banks[i]
            ]
            assert all(sum(r) == 0 for r in m) and all(
                sum(r) == 0 for r in zip(*m, strict=True)
            )
            return [r[:2] for r in m[:2]]

        old = rec["signal_times"][TARGET[i]][TARGET[j]]
        assert all(at(t)[0][0] == 0 for t in range(old))
        assert round(abs(at(old)[0][0]) * 10**8) == abs(
            rec["forward_minus_parked_1e8"][str(TARGET[i]) + str(TARGET[j])][old]
        )
        start = next(t for t in range(old + 1) if rank(at(t)))
        m = at(start)
        a, b = GAINS[i], GAINS[j]
        r = abs(score(m, a, b)) / ((1 + a) * (1 + b))
        assert r > Q(2, 10000)
        records[NAMES[i] + NAMES[j]] = dict(
            single=old,
            full=start,
            rank=rank(m),
            block=[[str(x) for x in row] for row in m],
            normalized=str(r),
        )
    assert [v["full"] for v in records.values()] == [2, 2, 2, 2, 1, 1]
    return dict(
        release=rec["release"],
        manifests=rec["manifests"],
        receipt_sha256=sha256(src.read_bytes()).hexdigest(),
        survey_sha256=rec["survey_sha256"],
        engine_sha256=engine,
        sites=dict(zip(NAMES, sites)),
        ports=banks,
        gains=GAINS,
        records=records,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(result(), indent=2))
