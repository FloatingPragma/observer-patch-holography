"""Read three signs at B in the C–B registration. Standard library only."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "return_phase/read.py"))
LAB = BASE["LAB"]
DATES = tuple(range(9, 28, 3))
MASKS = (3, 6, 9, 12, 19, 22, 25, 28)
CUBE = tuple(product((-1, 1), repeat=3))
POLES = tuple(product(range(3), (1, -1)))


def signs(word):
    """Does the current receipt end a run of three different payers?"""
    ops = [op & 7 for op in bytes.fromhex(word)]
    assert all(op < 6 for op in ops)
    return tuple(
        1 if sorted(ops[max(0, i - 2) : i + 1]) == [3, 4, 5] else -1
        for i, op in enumerate(ops)
        if op >= 3
    )


def report(word, c_marks):
    """Only B's own word and received marks enter the three signs."""
    b = signs(word)
    assert len(b) == len(c_marks) >= max(DATES) and c_marks == sorted(c_marks)
    result = []
    for t in DATES:
        m = c_marks[t - 1]
        assert m > 0 and m % 3 in (0, 1)
        z = 1 if m % 3 == 0 else -1
        result.append((b[t - 1], b[t - 4], z))
    return tuple(result)


U = (-1, 1)
B, C = LAB["B"], LAB["C"]
DECODE = run_path(str(HERE.parent / "circuit.py"))["BOOK"]["READ"]["READ"]["decode"]
NEW = run_path(str(HERE / "acquire.py"))
NEW_HASH = "b6e36bca9949001de0597e0cb4b4405b3957d56ab2255747be68c0ecff856e66"


def archives(kind):
    return {
        "train": (LAB["TRAIN"], BASE["TRAIN"], LAB["trials"](True)),
        "held": (BASE["SETUP"]["PATH"], BASE["HELD"], BASE["SETUP"]["trials"]()),
        "new": (NEW["PATH"], NEW_HASH, NEW["trials"]()),
    }[kind]


def panel(kind):
    """Group B's readings, U's dispatches and the two registration checks."""
    path, digest, designs = archives(kind)
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    runs = {}
    for (d, words, pairs, wide), wanted in zip(json.loads(raw), designs, strict=True):
        assert tuple(d) == wanted
        level, rot, descending, mode, q = d
        assert mode == 4
        _, sites, order, dist, off = LAB["panel"](level, rot, False)
        local = dict(zip(order, words, strict=True))

        def decode(x):
            w = bytes(op & 7 for op in bytes.fromhex(local[x]))
            return tuple(DECODE(sites[x], off[sites[x]], descending, w.hex()))

        for (fp, _), replay in zip(pairs, wide, strict=True):
            assert len(bytes.fromhex(fp)) == len(bytes.fromhex(replay)) == 32
            assert level != 5 or replay == fp
        c_at_c, c_at_b = pairs[0 if kind == "new" else 1][1]
        report_b = report(local[B], c_at_b)
        c = signs(local[C])
        for t, (_, _, z) in zip(DATES, report_b, strict=True):
            assert z == c[t - 1] == (1 if q & 16 else -1)
        assert LAB["step"](U, 2) == B and LAB["step"](B, 2) == U
        u, b = decode(U), decode(B)
        paid = [
            (i + 1, sum(op >= 3 for op in u[:i])) for i, op in enumerate(u) if op == 2
        ]
        got = [sum(v >= 3 for v in b[: i + 1]) for i, op in enumerate(b) if op == 5]
        assert len(paid) == len(got) >= 9
        cut = [i + 1 for i, v in enumerate(b) if v >= 3][8]
        marks = None
        if kind == "new":
            seq = pairs[1][1][1]
            assert len(seq) == len(c_at_b)
            marks = tuple(seq[i - 1] for i in got[:9])
        rows = runs.setdefault((level, rot, descending), {})
        assert q not in rows
        rows[q] = dict(
            report=report_b,
            ids=tuple(2 * sites[x] + dist[sites[x]] % 2 for x in (B, C, U)),
            signs=signs(local[B])[2:27:3],
            journal=(bytes.fromhex(local[B])[:cut], tuple(c_at_b[:9])),
            raw=bytes.fromhex(local[B]),
            incoming=c_at_b,
            other=(local[C], c_at_c),
            paid=paid[:9],
            got=got[:9],
            marks=marks,
            u_at_b=seq if kind == "new" else None,
            b_at_u=pairs[1][1][0] if kind == "new" else None,
            u_ops=u,
            dispatch=u[: paid[0][0]],
        )
    assert len(runs) == (4 if kind == "held" else 2)
    for rows in runs.values():
        assert len(rows) == (16 if kind == "held" else 32)
    return runs


def turn(data, steps=1):
    x, y, z = data
    for _ in range(steps % 4):
        x, y = -y, x
    return x, y, z


def cube(q):
    """Cohort allocation from the opening alone, before B's readings."""
    return tuple(1 if q & bit else -1 for bit in (2, 1, 16))


def pole_table(rows, k=0):
    """Counts out of four. Rows use the signs of the scheduled preparation."""
    return {
        pole: Counter(rows[q][k] for q in MASKS if cube(q)[pole[0]] == pole[1])
        for pole in POLES
    }


def score(rows):
    stats = Counter()
    assert {cube(q) for q in rows} == set(CUBE)
    for q, history in rows.items():
        for k, actual in enumerate(history):
            stats["from opening"] += actual == turn(cube(q), k)
            stats["from 9"] += k > 0 and actual == turn(history[0], k)
            for lag in (1, 2, 4):
                if k >= lag:
                    forecast = turn(history[k - lag], lag)
                    stats[3 * lag] += actual == forecast
        stats["Z repeats"] += len({r[2] for r in history}) == 1
    for k in range(len(DATES)):
        table = pole_table(rows, k)
        for (axis, sign), readings in table.items():
            target = Counter(turn(v, k) for v in CUBE if v[axis] == sign)
            assert sum(readings.values()) == 4
            stats["joint poles"] += readings == target
            for i in range(3):
                value = sum(n * v[i] for v, n in readings.items())
                wanted = sum(n * v[i] for v, n in target.items())
                stats["separate signs"] += value == wanted
    return dict(stats)


def bit(q, weight):
    return int(bool(q & weight))


def source(marks):
    """B's decoder uses only the marks it learned at payments from U."""
    assert marks[0] in (0, 2)
    a = 1 - marks[0] // 2
    return tuple(2 * (3 * k + 2 - a - n) - 1 for k, n in enumerate(marks))


def compare(rows):
    labels = {q: data["report"] for q, data in rows.items() if q in MASKS}
    stats = Counter()
    for q, data in rows.items():
        v = data["report"][0]
        assert data["ids"] == rows[0]["ids"]
        assert all(3 * k < i <= 3 * k + 3 for k, i in enumerate(data["got"]))
        j, credit = data["paid"][0]
        x12, x15 = data["signs"][3:5]
        stats["ordinal"] += (x12, x15) == (2 * (j % 2) - 1, 2 * int(j <= 2) - 1)
        stats["five signs"] += v == cube(q) and (x12, x15) == (
            2 * bit(q, 4) - 1,
            2 * bit(q, 8) - 1,
        )
        own = tuple(c for _, c in data["paid"])
        src = source(own)
        # Can the source make the prediction from just its first three payments?
        start = src[:3] + (2 * (j % 2) - 1,)
        stats["source cycle"] += all(s == start[k % 4] for k, s in enumerate(src))
        stats["own first six"] += sum(
            g == s for g, s in zip(data["signs"][:6], src[:6], strict=True)
        )
        stats["own last three"] += sum(
            g == s for g, s in zip(data["signs"][6:], src[6:], strict=True)
        )
        if data["marks"] is not None:
            marks = data["marks"]
            stats["stamp"] += sum(x == y for x, y in zip(own, marks, strict=True))
            test = source(marks)
            # Freeze the five later forecasts before looking at any more marks.
            forecast = source(marks[:4])
            stats["mask"] += sum(
                s == 2 * bit(q, (8, 1, 2, 4)[k % 4]) - 1 for k, s in enumerate(test)
            )
            for k, (s, g, i) in enumerate(
                zip(test, data["signs"], data["got"], strict=True)
            ):
                stats["lead"] += i < 3 * k + 3
                stats["leading hits"] += i < 3 * k + 3 and g == s
                stats["first six" if k < 6 else "last three"] += g == s
                if k >= 4:
                    stats["later"] += g == forecast[k % 4]
        if q & 4 or q + 4 not in rows:
            continue
        other = rows[q + 4]
        if data["marks"] is not None:
            assert data["marks"][:3] == other["marks"][:3]
            assert data["marks"][3] == other["marks"][3] + 1
            assert data["raw"][:19] == other["raw"][:19]
            assert data["u_at_b"][:10] == other["u_at_b"][:10]
            assert data["raw"][19] != other["raw"][19]
        stats["pairs"] += 1
        stats["same book"] += data["journal"] == other["journal"]
        stats["one issue"] += data["dispatch"] == (1,) + other["dispatch"] and other[
            "paid"
        ][0] == (j - 1, credit)
        stats["only X12"] += other["report"][0] == v and other["signs"][3:5] == (
            -x12,
            x15,
        )
    return score(labels), dict(stats)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for kind in ("train", "held", "new"):
        for key, rows in panel(kind).items():
            print(kind, key, rows[0]["ids"], compare(rows))
