"""Test a cost bias among approved, funded odd offers on two free preparations."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from math import cosh, log
from pathlib import Path

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same
from model.candidate_laws.duet.openwave.calorimeter import release

DIR = Path(law.__file__).resolve().parent / "openwave"
SMALL = "51a5341fe71fb5692364d3fcdd23fd356099f3ae38a589101501cf1bb7c910cc"
LARGE = "31350c2197bff9e9a4c75e808e212a35a0cd663248dd2074db0949da49aa7c31"
GRAPH, _, C, _ = release.setup()
PAIRS = [tuple(r) for r in GRAPH[0].pair.tolist()]
FACES = law.ExponentialRepair([1] * 20, *GRAPH).face_homes
BOUNDARIES = [[(i, int(c)) for i, c in enumerate(v) if c] for v in C.T]


def trials(path, pin):
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == pin
    text = raw.decode()
    at = 1
    reader = json.JSONDecoder()
    while at < len(text) - 1:
        obj, at = reader.raw_decode(text, at)
        yield obj
        if text[at] == ",":
            at += 1
        else:
            assert at == len(text) - 1


def count(rows, opening, small, table, totals):
    load = opening.copy()
    q = [6 if small else 38] * 20
    if small:
        q[0] = q[4] = q[6] = 7
    edges = [0] * 30
    nstrict = 0
    for kind, k, choice, mask, amount, *other in rows:
        # The low-budget archive uses "amount" for the status, the high
        # budget one for the net charge in halves. No detector value enters.
        totals["offers"] += 1
        homes = (FACES if kind == 1 else PAIRS)[k]
        before = [q[x] for x in homes]
        if small:
            assert other[0] == before
            moved_tags = len(other) - 2
        else:
            moved_tags = 0 if kind == 1 else len(other)
        expected = 0
        if mask != (1 << len(homes)) - 1:
            totals["waits"] += 1
        elif kind == 1:
            cycle = BOUNDARIES[k]
            d = sum(edges[e] * s for e, s in cycle)
            if abs(d) > 2:
                direction = 1 if d > 0 else -1
                for e, s in cycle:
                    edges[e] -= direction * s
                q[homes[choice]] += 2 * (2 * abs(d) - 5)
        elif kind == 2:
            u, v = homes[choice], homes[1 - choice]
            if q[u] > 6:
                q[u] -= 1
                q[v] += 1
        else:
            a, b = homes
            gain = load[b] - load[a]
            if gain:
                strict = int(abs(gain) == 2)
                f = 1 if gain > 0 else -1
                cost = 1 + 2 * edges[k] * f
                # Both alternatives must be affordable. No choice used above.
                debit = cost - 2 * strict
                if min(before) - debit < 6:
                    totals["refused"] += 1
                else:
                    move = strict or choice == int(f > 0)
                    if not strict:
                        table[cost, int(move)] += 1
                    if move:
                        q[a], q[b] = q[b] - debit, q[a] - debit
                        load[a] += f
                        load[b] -= f
                        edges[k] += f
                        expected = 2 + 2 * strict
                        nstrict += strict
        assert moved_tags == expected
        after = [q[x] for x in homes]
        if small:
            assert other[1] == after
        else:
            assert amount == sum(before) - sum(after)
            if kind == 1:
                assert other[0] == sum(edges[e] * s for e, s in BOUNDARIES[k])
    assert nstrict == (1 if small else 2)
    assert load == [1] * 20
    totals["trials"] += 1


def sample(small):
    totals = Counter()
    table = Counter()
    if small:
        for s, rows, after in trials(DIR / "free_age/release.json.gz", SMALL):
            count(rows, [1 + s, 1 - s] + [1] * 18, True, table, totals)
        assert totals["trials"] == 6144
    else:
        for (i, j, _), rows in zip(
            release.keys(), trials(DIR / "calorimeter/runs.json.gz", LARGE), strict=True
        ):
            x, y = release.PROBES[i][:: 1 - 2 * j]
            load = [1] * 20
            load[2] = load[x] = 2
            load[0] = load[y] = 0
            count(rows, load, False, table, totals)
        assert totals["trials"] == 24
    return table, totals


def fit(tab):
    def gain(k):
        return sum(
            n * (log(cosh(k * c / 2)) + k * (2 * m - 1) * c / 2)
            for (c, m), n in tab.items()
        )

    def end(s):
        a, b = 0, s
        while gain(b) < log(100):
            b *= 2
            if abs(b) > 64:
                return None
        for _ in range(60):
            x = (a + b) / 2
            if gain(x) > log(100):
                b = x
            else:
                a = x
        return b

    return dict(
        approved_odd=sum(tab.values()),
        hold_move={
            str(c): [tab.get((c, m), 0) for m in (0, 1)]
            for c in sorted({c for c, m in tab})
        },
        log_gain={str(k): gain(k / 16) for k in (-1, 1)},
        interval=[end(-1), end(1)],
    )


def collect():
    low, lt = sample(True)
    high, ht = sample(False)
    costly = Counter({k: n for k, n in high.items() if abs(k[0]) > 1})
    return dict(
        low_sha256=SMALL,
        high_sha256=LARGE,
        low={**lt, **fit(low)},
        high={**ht, **fit(high)},
        costly=fit(costly),
        pooled=fit(low + high),
    )


RECEIPT = Path(__file__).with_suffix(".json")


def verify():
    if not __debug__:
        raise RuntimeError("Use assertions")
    data = collect()
    assert same(data, json.loads(RECEIPT.read_text()))
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(collect(), indent=2) + "\n")
    print(json.dumps(verify(), indent=2))
