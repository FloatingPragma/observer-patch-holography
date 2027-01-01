"""Matched work budgets, variable entropy on the four-home aperture.

Read both signed-book archives. With --acquire repeat all fifteen native runs.
"""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OM = run_path(str(HERE / "omission.py"))
P = OM["D"]
PANEL = OM["PANEL"]
START = (0, 0, 0, 0)
HOMES = OM["SITES"]
BITS = tuple(product(range(2), repeat=2))
DIGEST = {
    "offsets": "4eb84a206e5ec62606a91da444de0e3499bead69e21e8f56afa8e184e3a6d158",
    "pooled": "45037271192d52eb9b68759de9f66fd40dd490aaaa3b8a8f82275ce88f25aa1a",
}


def programs(pooled):
    if pooled:
        head = [0, 0, 65, 33]
        triples = [(7, 0, 33), (0, 7, 33), (7, 33, 0), (33, 0, 7)]
    else:
        head = [33]
        triples = [(0, 33, 7), (7, 0, 33), (33, 0, 7), (7, 33, 0)]

    def prefix(a, b):
        return [*head, *triples[2 * a + b], 0, 0, 65, *triples[3 - 2 * a - b]]

    base = P["PLAN"]["cycle"](OM["MOVE"], OM["STARTS"], prefix(0, 0), [1] * 4)
    assert len(base) == 216 and base[: len(prefix(0, 0))] == prefix(0, 0)
    return {(a, b): prefix(a, b) + base[len(prefix(0, 0)) :] for a, b in BITS}


def schedules(pooled):
    yield from ([t] for t in BITS)
    for h in (4, 11) if pooled else (4,):
        yield [(1, 1)] + [(0, 0)] * (h - 1)
        moved = [(1, 0), (0, 1)] if pooled else [(0, 1), (1, 0)]
        yield moved + [(0, 0)] * (h - 2)


def two_sided():
    # Both orientations in one balanced 648-grant word.
    words = programs(True)

    def prefix(x, y):
        return words[x][:13] + [0, 0, 65] + words[y][4:13]

    base = P["PLAN"]["cycle"](OM["MOVE"], OM["STARTS"], prefix((0, 0), (0, 1)), [3] * 4)
    assert len(base) == 648
    return {
        (sign, i, j): prefix((i, i ^ int(sign > 0)), (j, j ^ int(sign >= 0)))
        + base[25:]
        for sign in (-1, 0, 1)
        for i, j in BITS
    }


def compare_both(bank, q, change):
    # All 12 branches run in one bank, each followed by the next
    # at the same naturally restored opening.
    local = {}
    sequence = []
    for key, word in two_sided().items():
        sign, i, j = key
        full = circuit(word, True)
        local[key] = books(full)
        sequence.extend(full)
        if sign == 0:
            assert set(Counter((s, u) for s, u, _ in full).values()) == {3}
        assert Counter(p for _, _, p in full) == Counter(
            {p: 3 * n + sign * change[p] for p, n in q.items()}
        )
    native(bank, sequence, 36)
    for omit in ([7], [0, 33]):

        def law(sign):
            return Counter(
                tuple(local[sign, i, j][u] for u in HOMES if u not in omit)
                for i, j in BITS
            )

        assert law(-1) == law(0) == law(1)


def acquire(pooled):
    engine = run_path(str(HERE / "acquire.py"))["BANK"]
    words = programs(pooled)
    banks = []
    for run in schedules(pooled):
        sequence = [u for t in run for u in words[t]]
        banks.append(engine["acquire"]([*engine["F"]["WARM"], *sequence, *sequence]))
    if pooled:
        sequence = [u for w in two_sided().values() for u in w]
        banks.append(engine["acquire"]([*engine["F"]["WARM"], *sequence, *sequence]))
    return json.dumps(banks, sort_keys=True, separators=(",", ":")).encode()


def circuit(word, pooled):
    s = START
    rows = []
    for u in word:
        rows.append((s, u, OM["ROUTES"][s, u][0]))
        s = OM["MOVE"][s][u]
    assert s == START
    j = 4 if pooled else 1
    assert rows[j][0] == rows[j + 6][0] == ((0, 1, 2, 2) if pooled else (0, 0, 1, 0))
    return rows


def books(rows):
    # Each issue and its preceding sender. None marks a funded issue.
    local = {u: [] for u in HOMES}
    for _, _, path in rows:
        source = None
        for u, d in path:
            local[u].append((source, d))
            source = u
    return {u: tuple(w) for u, w in local.items()}


def native(bank, rows, h):
    # Recover observed paths before checking the scheduled cuts.
    hist, _, ticks = P["read"](PANEL, bank)
    assert hist == Counter(path for _, _, path in rows)
    assert [ticks[u] for u in HOMES] == [108 * h, 54 * h, 54 * h, 54 * h]
    r = P["PASS"]["LOC"]["R"]
    warm = r["book"](r["WARM"])
    tape = {u: bytearray.fromhex(w) for u, w in zip(HOMES, warm["books"], strict=True)}
    funding = warm["funding"].copy()
    cuts = warm["cuts"].copy()
    for _, buyer, path in rows * 2:
        funding.append([buyer, len(tape[buyer]), 1])
        src = None
        for u, d in path:
            if src is not None:
                tape[u].append(3 + PANEL["incoming"][str(u)].index(src))
            tape[u].append(d)
            src = u
        cuts.append([len(tape[u]) for u in HOMES])
    assert [tape[u].hex() for u in HOMES] == bank["books"]
    assert sorted(funding) == bank["funding"]
    assert cuts == bank["cuts"] and len(cuts) == bank["collector"]


def prediction(q, pooled):
    # A positive phase disagreement adds this signed count vector.
    change = Counter()
    if pooled:
        active = [
            ((0, 0), (33, 2), (0, 1), (7, 1)),
            ((0, 1), (7, 2), (0, 2), (65, 2)),
            ((0, 0), (33, 2), (0, 1), (7, 2), (0, 2), (65, 2)),
            ((0, 1), (7, 1)),
        ]
        assert [q[p] for p in active] == [2, 2, 1, 6]
        assert [P["sweep"](p) for p in active] == [1, 1, 2, 0]
        change.update(dict(zip(active, (1, 1, -1, -1), strict=True)))
        # At the maximum the product of the two increased counts
        # equals the product of the two decreased counts.
        d = Fraction(2, 11)
        assert (2 + d) ** 2 == (1 - d) * (6 - d)
    else:
        for z in (0, 1):
            p = ((33, 2), (0, 1), (7, z))
            r = ((0, 0),) + p
            assert (q[p], q[r]) == (3, 2)
            assert P["sweep"](p) == P["sweep"](r) == 1
            change[p] = 2 * z - 1
            change[r] = 1 - 2 * z
    assert sum(P["sweep"](p) * v for p, v in change.items()) == 0
    return change


def check(name):
    pooled = name == "pooled"
    raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    if sys.argv[1:]:
        assert acquire(pooled) == raw
    rows = {t: circuit(word, pooled) for t, word in programs(pooled).items()}
    local = {t: books(r) for t, r in rows.items()}
    q = Counter(OM["ROUTES"][s, u][0] for s in OM["OPENINGS"] for u in HOMES)
    assert len(q) == 51
    change = prediction(q, pooled)
    for (a, b), book in local.items():
        # First bit in the first triple at 33, second at 7. The
        # second experiment uses the opposite convention for b.
        j = 4 if pooled else 1
        earlier = books(rows[a, b][:j])
        assert (book[33][len(earlier[33])][0] is None) == bool(a)
        assert (book[7][len(earlier[7])][0] is None) == bool(b ^ pooled)
        assert [len(book[u]) for u in HOMES] == [162, 108, 108, 108]
        for u in HOMES:
            assert Counter(book[u]) == Counter(local[0, 0][u])
            uses_a = u == 33 or (pooled and u == 0)
            assert book[u] == local[a if uses_a else 0, b if u == 7 else 0][u]
        hist = Counter(p for _, _, p in rows[a, b])
        assert hist == (q if a == b else q + change)
        if a == b:
            assert {(s, u) for s, u, p in rows[a, b]} == set(
                product(OM["OPENINGS"], HOMES)
            )
        assert [
            x == y for x, y in zip(P["margins"](q), P["margins"](hist), strict=True)
        ] == [a == b or pooled, True, a == b]

    # Compare complete book distributions for fixed starting epochs.
    for omit in ([7], [0, 33]) if pooled else ([7], [33]):

        def laws(d):
            return Counter(
                tuple(local[a, b][u] for u in HOMES if u not in omit)
                for a, b in BITS
                if a ^ b == d
            )

        assert laws(0) == laws(1)

    def reports(full):
        return tuple((p[-1], P["sweep"](p)) for _, _, p in full)

    if not pooled:

        def unnumbered(block):
            return Counter(tuple(u for u, _ in p) for _, _, p in block)

        assert all(unnumbered(x) == unnumbered(rows[0, 0]) for x in rows.values())
        assert all(reports(rows[0, b]) == reports(rows[1, b]) for b in (0, 1))

    banks = json.loads(raw)
    if pooled:
        compare_both(banks.pop(), q, change)
    for bank, run in zip(banks, schedules(pooled), strict=True):
        h = len(run)
        full = [entry for t in run for entry in rows[t]]
        native(bank, full, h)
        m = sum(a ^ b for a, b in run)
        assert Counter(p for _, _, p in full) == Counter(
            {p: h * n + m * change[p] for p, n in q.items()}
        )
        if h > 1:
            if m == 0:
                reference = full
                continue
            assert m == 2
            for u, w in books(reference).items():
                shifted = 7 if pooled else 33
                assert books(full)[u] == (w[-108:] + w[:-108] if u == shifted else w)
            if not pooled:
                assert reports(reference) == reports(full)
    print(
        name,
        len(json.loads(raw)),
        "native banks, paths, books, budgets and offsets agree",
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. --acquire repeats the registered programs.")
    for example in DIGEST:
        check(example)
