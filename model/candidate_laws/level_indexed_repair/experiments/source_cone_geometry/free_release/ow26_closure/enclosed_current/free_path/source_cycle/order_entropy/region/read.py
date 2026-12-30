"""Compare receipt algebras and their equal-distinct-history reference."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import isclose, log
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


def reports(panel, witness, door, shots):
    """Match both ends of all working sends, including labels and ordinals."""
    sites = panel["sites"]
    control = witness["unmarked"]
    assert set(witness) == {"live", "fixed", "unmarked", "unfunded"}
    measured_credits = shots[-1]["credit"][:]
    measured_debits = shots[-1]["debit"][:]
    for idx, u in enumerate(sites):
        w = bytes.fromhex(shots[-1]["words"][str(u)])
        measured_debits[idx] += sum((symbol % 8) < 3 for symbol in w)
        measured_credits[idx] += sum((symbol % 8) >= 3 for symbol in w)
    for case in witness.values():
        assert case["start_credit"] == measured_credits
        assert case["start_debit"] == measured_debits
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
        # Locate the incoming ticket using ONLY the recipient's payer, version
        # and credit. The opening table gives the sender's matching ordinal.
        source_slot = 3 + panel["incoming"]["0"].index(7)
        book0 = bytes.fromhex(shot["words"]["0"])
        entry = next(i for i, w in enumerate(book0) if w % 8 == source_slot)
        credit = measured_credits[0] + sum(w % 8 >= 3 for w in book0[: entry + 1])
        version = measured_credits[0] + measured_debits[0] + entry + 1
        outgoing = panel["doors"]["7"].index(0)
        hand = panel["hands"][1]
        before = measured_debits[1]
        ordinal = 1 + before // 3 + int((outgoing - hand) % 3 < before % 3)
        tags = [w // 8 for w in bytes.fromhex(shot["words"]["7"]) if w % 8 == outgoing]
        assert book0[entry] // 8 == tags[0] == marks[0]
        stamp = ((7, outgoing, ordinal), version, credit)
        if key == "live":
            assert book0[entry] // 8 in (1, 2, 4)
            assert (book0[entry] // 8).bit_length() - 1 == door
            live_stamp = stamp
        else:
            assert live_stamp == stamp
    return live_stamp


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
            stamp = reports(panel, controls[arm], door, shots)
            counts = tuple(val.count(d) for val, _ in books for d in range(3))
            rows.append(
                dict(
                    phase=phase,
                    door=door,
                    books=books,
                    counts=counts,
                    key=(phase, books),
                    arm=arm,
                    stamp=stamp,
                )
            )

    def mask(fn):
        return tuple(
            int(fn(rows[j]) != fn(rows[j + 1])) for j in range(0, len(rows), 2)
        )

    seed = int(key.split("/")[0])

    def phases_visible(fn):
        return tuple(
            p for p, different in zip(phases, mask(fn), strict=True) if different
        )

    expected = {
        1477: ((0, 3, 5), (4, 5), (0, 3, 4, 5)),
        2026: ((2, 3, 8), (3,), (2, 3, 8)),
    }
    first, caller, both = expected[seed]
    assert phases_visible(lambda r: r["door"]) == first
    for with_funding in (False, True):

        def owner_book(r, i):
            return r["books"][i] if with_funding else r["books"][i][0]

        assert phases_visible(lambda r: owner_book(r, 0)) == caller
        assert phases_visible(lambda r: owner_book(r, 1)) == first
        assert phases_visible(lambda r: (owner_book(r, 0), owner_book(r, 1))) == both
    assert phases_visible(lambda r: r["books"]) == both
    assert len(set(first) - set(caller)) == 2
    for j in range(0, len(rows), 2):
        assert rows[j]["stamp"] == rows[j + 1]["stamp"]
        assert rows[j]["counts"] == rows[j + 1]["counts"]
    if seed == 1477:
        assert rows[0]["phase"] == rows[1]["phase"] == 0
        assert [r["door"] for r in rows[:2]] == [0, 1]
        assert rows[0]["stamp"] == ((7, 2, 1), 2, 1)
    # The fair twelve experimental arms give each distinguished order a
    # conditional bit at that phase. P is retained in every comparison.
    assert Q(len(both) - len(first), 6) == (Q(1, 6) if seed == 1477 else 0)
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
    assert len(widths) == 9 and n == (10 if seed == 1477 else 9)
    assert {cell: size for cell, size in widths.items() if size != 1} == (
        {(4, 2): 2} if seed == 1477 else {}
    )
    assert panel["doors"]["33"][2] == 0 and panel["doors"]["65"][2] == panel["sink"]
    if seed == 1477:
        # A directly checkable two-door certificate, valid on this support.
        for r, bit in zip(records, k, strict=True):
            ledger = {
                u: w for u, (w, _) in zip(panel["sites"], r["books"], strict=True)
            }
            assert (
                bit == int(r["phase"] == 4) == ledger[33].count(2) - ledger[65].count(2)
            )
    marginal = indicators(p) + indicators(y)
    conditions = {
        "fixed admission": [[1] * n],
        "phase marginal": indicators(p),
        "phase and door marginals": marginal,
        "joint distribution of directed counts": indicators(counts),
        "mean on every door": [*zip(*counts, strict=True), [1] * n],
        "marginals and count distribution": marginal + indicators(counts),
    }
    expected_nullities = (9, 4, 2, 4, 4, 2) if seed == 1477 else (8, 3, 1, 3, 3, 1)
    for (name, equations), dimension in zip(
        conditions.items(), expected_nullities, strict=True
    ):
        basis = nullspace(equations, n)
        assert len(basis) == dimension
        assert all(sum(v) == 0 for v in basis)
        log_slopes = [sum(a * b for a, b in zip(v, k, strict=True)) for v in basis]
        assert any(log_slopes) == (name == "fixed admission" and seed == 1477)
        # H'(P,Y)=-sum_i v_i log(width_i/n), in nats. Only multiplicities
        # one and two occur. Exact slopes above are in units ln(2).
        for v, kdot in zip(basis, log_slopes, strict=True):
            grad = -sum(vv * log(dd / n) for vv, dd in zip(v, d, strict=True))
            assert isclose(grad, -float(kdot) * log(2), abs_tol=1e-12)
    entropy = -sum(dd / n * log(dd / n) for dd in widths.values())
    capacity = sum(log(dd) for dd in d) / n
    assert isclose(entropy + capacity, log(n), abs_tol=1e-12)
    # The reference is uniform over distinct complete transcripts, which
    # assigns each coarse cell its multiplicity/n.
    assert Q(sum(k), n) == (Q(1, 5) if seed == 1477 else 0)
    if seed == 1477:
        single = next(
            i for i, r in enumerate(records) if r["phase"] == 0 and r["door"] == 0
        )
        doubled = next(
            i for i, r in enumerate(records) if r["phase"] == 4 and r["arm"] == "late"
        )
        assert k[doubled] - k[single] == 1  # transfer t between these histories
    print(
        f"{key}: phase-and-door register delivered in all 12 reports; "
        f"{n} distinct transcripts, {len(widths)} outcomes, constrained entropy slopes verified."
    )
    return rows, records


def read():
    old = load(HERE.parents[1] / "books.json.gz")
    held = load(HERE.parent / "books.json.gz")
    relay = load(HERE / "reports.json.gz")
    assert (
        old.keys()
        == held.keys()
        == relay.keys()
        == {"1477/0", "1477/1", "2026/0", "2026/1"}
    )
    return {key: analyse(key, old[key], held[key], relay[key]) for key in sorted(old)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
