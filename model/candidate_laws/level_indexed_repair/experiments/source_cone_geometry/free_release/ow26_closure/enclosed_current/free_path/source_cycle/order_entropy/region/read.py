"""Compare receipt algebras and their equal-distinct-history reference."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load = BASE["load"]


def local(shots, site):
    book = b""
    funding = []
    for shot in shots:
        if shot["payer"] == site:
            funding.append((len(book), shot["units"]))
        book += bytes.fromhex(shot["words"][str(site)])
    return book, tuple(funding)


def reports(panel, witness, door):
    """Match both ends of all working sends, including labels and ordinals."""
    sites = panel["sites"]
    control = witness["unmarked"]
    assert witness["unfunded"]["collected"] == 0
    assert all(not w for w in witness["unfunded"]["words"].values())
    for key, symbol in (("live", 1 << door), ("fixed", 1), ("unmarked", 0)):
        shot = witness[key]
        assert (
            shot["collected"] == 3 and shot["start_credit"] == control["start_credit"]
        )
        assert shot["start_debit"] == control["start_debit"]
        issued, received = defaultdict(list), defaultdict(list)
        for u in sites:
            w = bytes.fromhex(shot["words"][str(u)])
            assert bytes(n % 8 for n in w).hex() == control["words"][str(u)]
            for word in w:
                side, tag = word % 8, word // 8
                if side < 3:
                    v = panel["doors"][str(u)][side]
                    issued[u, v].append(tag)
                else:
                    v = panel["incoming"][str(u)][side - 3]
                    assert v >= 0
                    received[v, u].append(tag)
        assert {
            edge: val for edge, val in issued.items() if edge[1] != panel["sink"]
        } == dict(received)
        marks = received[7, 0]
        assert marks and all(tag == symbol for tag in marks)
        if key == "live":
            assert marks[0].bit_length() - 1 == door


def nullspace(rows, n):
    matrix = [list(map(Q, row)) for row in rows]
    pivots = []
    for col in range(n):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        v = [x / matrix[rank][col] for x in matrix[rank]]
        matrix[rank] = v
        for i, row in enumerate(matrix):
            if i != rank and row[col]:
                matrix[i] = [a - row[col] * b for a, b in zip(row, v, strict=True)]
        pivots.append(col)
    vectors = []
    for col in range(n):
        if col in pivots:
            continue
        v = [Q(0)] * n
        v[col] = Q(1)
        for j, pivot in enumerate(pivots):
            v[pivot] = -matrix[j][col]
        assert all(sum(a * b for a, b in zip(v, row, strict=True)) == 0 for row in rows)
        vectors.append(v)
    return vectors


def indicators(labels):
    return [[int(x == v) for x in labels] for v in dict.fromkeys(labels)]


def analyse(key, panel, held, relay):
    phases, _, _ = BASE["check"](key, panel, held)
    rows = []
    for phase, pair, controls in zip(phases, held, relay, strict=True):
        for arm in ("late", "early"):
            shots = pair[arm]
            books = tuple(local(shots, u) for u in panel["sites"])
            word, fund = books[1]
            door = word[fund[0][0]]
            assert 0 <= door < 3
            reports(panel, controls[arm], door)
            counts = tuple(val.count(d) for val, _ in books for d in range(3))
            rows.append(
                dict(
                    phase=phase,
                    door=door,
                    books=books,
                    counts=counts,
                    key=(phase, books),
                    arm=arm,
                )
            )

    def mask(fn):
        return tuple(
            int(fn(rows[j]) != fn(rows[j + 1])) for j in range(0, len(rows), 2)
        )

    first = mask(lambda r: r["door"])
    full = mask(lambda r: r["books"])
    blind = mask(lambda r: r["books"][0])
    assert all(m <= n for m, n in zip(first, full, strict=True))
    print(
        key,
        "order visible at phases for 7 door / complete / 0's own book:",
        first,
        full,
        blind,
        "0's own book misses",
        sum(f and not b for f, b in zip(first, blind, strict=True)),
    )
    alternatives = {}
    for r in rows:
        old = alternatives.setdefault(r["key"], r)
        for field in ("phase", "door", "counts"):
            assert old[field] == r[field]
    records = list(alternatives.values())
    n = len(records)
    p = [r["phase"] for r in records]
    y = [r["door"] for r in records]
    widths = Counter(zip(p, y, strict=True))
    d = [widths[a, b] for a, b in zip(p, y, strict=True)]
    assert {1, 2} >= set(d)
    k = [x - 1 for x in d]
    counts = [r["counts"] for r in records]
    total = [[1] * n]
    preserve_margins = indicators(p) + indicators(y)
    for label, equations in {
        "funding only": total,
        "P,Y both marginals": preserve_margins,
        "full directed totals in distribution": indicators(counts),
        "mean directed totals": list(zip(*counts, strict=True)) + total,
        "marginals plus full directed totals": preserve_margins + indicators(counts),
    }.items():
        basis = nullspace(equations, n)
        derivatives = [-sum(a * b for a, b in zip(v, k, strict=True)) for v in basis]
        witness = next((v for v, g in zip(basis, derivatives, strict=True) if g), None)
        print(
            " ",
            label,
            "nullity",
            len(basis),
            "nonzero entropy slope?",
            witness is not None,
        )
        if witness is not None:
            print(
                "   step",
                [(i, str(x)) for i, x in enumerate(witness) if x],
                "slope in ln2 units",
                -sum(a * b for a, b in zip(witness, k, strict=True)),
            )
    print("  support, counts per interior outcome", n, dict(widths))
    return rows, records


def read():
    old = load(HERE.parents[1] / "books.json.gz")
    held = load(HERE.parent / "books.json.gz")
    relay = load(HERE / "reports.json.gz")
    assert old.keys() == held.keys() == relay.keys()
    return {key: analyse(key, old[key], held[key], relay[key]) for key in sorted(old)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
