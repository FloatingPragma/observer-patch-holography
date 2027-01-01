"""Exact response matrices, pooling and distinguishability of further inputs."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).resolve().with_name("read.py")))
CUBE, POLES, MASKS, turn = (LAB[key] for key in ("CUBE", "POLES", "MASKS", "turn"))


def vector(axis, sign):
    return tuple(sign * int(k == axis) for k in range(3))


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def support_certificates(table):
    # At the new column one row changes from impossible to possible.
    order = ((1, 1, 1), (1, 1, -1), (1, -1, -1), (-1, -1, -1))
    for j, p in enumerate(((0, 1), (2, -1), (1, -1), (0, -1))):
        assert table[p][order[j]] == 1
        assert all(table[p][old] == 0 for old in order[:j])

    # A single nonnegative outer product cannot cover two marked entries.
    columns = (
        (1, 1, 1),
        (-1, -1, -1),
        (-1, 1, 1),
        (1, -1, -1),
        (-1, -1, 1),
        (1, 1, -1),
    )
    marked = list(zip(POLES, columns, strict=True))
    assert all(table[p][v] == 1 for p, v in marked)
    assert all(
        table[p][w] * table[q][v] == 0 for (p, v), (q, w) in combinations(marked, 2)
    )


def response(rows):
    """Check all d=2 marginal and d=4 joint predictions on the six pools."""
    table = LAB["pole_table"](rows)
    support_certificates(table)
    whole = Counter(LAB["MASKS"])
    for i in range(3):
        pools = [Counter(q for q in MASKS if LAB["cube"](q)[i] == a) for a in (-1, 1)]
        assert pools[0] + pools[1] == whole
        assert table[i, 1] + table[i, -1] == Counter(CUBE)
    effects = {v: (1, *v) for v in CUBE}
    for i in range(4):
        for j in range(4):
            assert sum(u[i] * u[j] for u in effects.values()) == 8 * int(i == j)
    for k in range(len(LAB["DATES"])):
        readings = LAB["pole_table"](rows, k)
        assert {rows[q][k] for q in MASKS} == set(CUBE)
        for p in POLES:
            r = turn(vector(*p), k)
            for i in range(3):
                positives = sum(n for v, n in readings[p].items() if v[i] == 1)
                assert positives == 2 * (1 + r[i])
            for v, u in effects.items():
                assert 4 * readings[p][v] == dot((1, *r), u) ** 2
    assert all(rows[q][2][0] == -1 for q in MASKS if LAB["cube"](q)[0] == 1)


def controls(bank):
    """Another eight openings and a check using the individual histories."""
    labels = {q: bank[q]["report"] for q in MASKS}
    response(labels)
    other = {q ^ 12: bank[q ^ 12]["report"] for q in MASKS}
    assert not (set(labels) & set(other))
    for q, data in labels.items():
        x, y, z = data[0]
        partner = other[q ^ 12]
        assert partner[0] == (x, y, z)
        assert (data[1][0], data[2][0]) == (-y, -x)
        assert (partner[1][0], partner[2][0]) == (y, x)
        assert bank[q]["signs"][0] != bank[q ^ 12]["signs"][0]
    assert len({(*d["report"][0], *d["signs"][3:5]) for d in bank.values()}) == len(
        bank
    )


def ties(bank):
    """Identical retained prefix, new input and an earlier distinction at U."""
    groups = {}
    for q, item in bank.items():
        groups.setdefault(item["journal"], []).append(q)
    double = {tuple(sorted(g)) for g in groups.values() if len(g) > 1}
    assert double == {(q, q + 4) for q in (2, 3, 10, 11, 18, 19, 26, 27)}
    for q, r in double:
        a, b = bank[q], bank[r]
        assert len(a["journal"][0]) == 15
        assert a["raw"][:18] == b["raw"][:18]
        assert all(x % 8 < 3 for x in a["raw"][15:18])
        assert (a["raw"][18] % 8, b["raw"][18] % 8) == (5, 3)
        assert a["incoming"][9] != b["incoming"][9]
        assert a["other"] == b["other"]
        assert a["signs"][3] != b["signs"][3]
        assert a["paid"][0][1] == b["paid"][0][1]
        assert a["paid"][0][0] == b["paid"][0][0] + 1
    return len(groups)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for kind in ("train", "held", "new"):
        for key, bank in LAB["panel"](kind).items():
            if key[0] == 202:
                controls(bank)
                print(key, "joint certificate passed,", len(bank), "distinct histories")
                if kind == "train":
                    print(
                        "Best credit-9 local score for X12", ties(bank), "/", len(bank)
                    )
