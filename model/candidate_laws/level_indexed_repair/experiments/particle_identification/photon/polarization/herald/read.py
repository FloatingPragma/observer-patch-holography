"""Compare a pre-query herald to selection on Ada's measured answer. Standard library only."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "score.py"))
DONORS = tuple(PARENT["DONORS"])
SETTINGS = ("12+3@3", "0+3@5")
POLES = tuple(zip(PARENT["WORDS"], PARENT["POLES"][:4], strict=True))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def first_ticket(books, receiver):
    local = books[str(receiver)]
    for w in bytes.fromhex(local["words"]):
        side = (w & 7) - 3
        if side < 0:
            continue
        payer = local["priority"][side]
        peer = books[str(payer)]
        k = peer["near"].index(receiver)
        outgoing = next(x for x in bytes.fromhex(peer["words"]) if (x & 7) == k)
        assert outgoing >> 3 == w >> 3
        assert peer["sent"][k] == local["received"][side]
        return payer, local["credit"] + 1, peer["sent"][k] + 1
    return None


def cases():
    original = load(HERE.parent / "patch-books.json.gz")["1478"]
    unrestricted = load(HERE.parent / "held-books.json.gz")
    routed = load(HERE / "books.json.gz")
    assert original["cold"] == unrestricted["cold"] == routed["cold"]
    heard, signatures, closes = {}, {}, {}
    for donor in DONORS:
        row = routed["runs"][donor]
        source = row["source"]
        assert source == original["branches"][donor]["source"]
        assert source["0"]["words"] == "" and source["12"]["credit"] == 1903
        opening = first_ticket(source, 12)
        heard[donor] = opening[0] if opening else None
        if opening:
            assert opening[1] == 1904
        accepts = heard[donor] in (25, 27)
        for q, key in enumerate(SETTINGS):
            run = row["settings"][key]
            close = first_ticket(run["close"], 12)
            assert close[0] == 5
            closes[donor, q] = close[1]
            reference = unrestricted["branches"][donor][key]
            final = PARENT["first_frame"](reference["books"])
            assert final == reference["first"]
            pre = original["branches"][donor][key.split("+")[0]]["0"]
            if accepts:
                assert run["query"]["first"]["0"] == pre
                assert run["query"]["last"] == reference["books"]
            else:
                assert run["query"] is None
                assert run["close"]["12"]["credit"] == source["12"]["credit"] + sum(
                    (w & 7) >= 3 for w in bytes.fromhex(source["12"]["words"])
                )
            # Complete compact query-setup words at 0, and marks up to the first
            # positively funded response. No later word contributes to selection.
            final_row = reference["books"]["0"]
            assert (bytes.fromhex(final_row["words"])[0] & 7) >= 3
            signatures[q, donor] = (
                pre["words"],
                tuple(pre["retainedBeaCredit"]),
                tuple(final.items()),
            )
    assert list(heard.values()) == [5, 25, 27, None]
    assert all(closes["128", q] == 1904 for q in range(2))
    groups, rows = [], []
    for q in range(2):
        table = defaultdict(list)
        for donor in DONORS:
            table[signatures[q, donor]].append(donor)
        groups.append(tuple(tuple(group) for group in table.values()))
        for word, pair in POLES:
            for i in pair:
                donor = DONORS[i]
                group = tuple(table[signatures[q, donor]])
                rows.append((word, q, donor, group, int(word[q])))
    assert groups == [(("5",), ("25", "27", "128")), (("5",), ("25", "128"), ("27",))]
    return rows, groups, closes


def vertex_rank(mat):
    rows = [list(map(F, r)) for r in mat]
    rank = 0
    for j in range(len(rows[0])):
        pivot = next((k for k in range(rank, len(rows)) if rows[k][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for k in range(rank + 1, len(rows)):
            fac = rows[k][j] / rows[rank][j]
            rows[k] = [a - fac * b for a, b in zip(rows[k], rows[rank], strict=True)]
        rank += 1
    return rank


def audit():
    rows, groups, closes = cases()
    counts = defaultdict(Counter)
    for _, q, _, group, truth in rows:
        counts[q, group][truth] += 1
    # Query two's singleton 5 is tied. Majority on each observed signature is optimal.
    vote = {k: max(v, key=v.get) for k, v in counts.items()}

    def score(accept):
        cells = {(word, q): [0, 0] for word, _ in POLES for q in range(2)}
        for word, q, donor, group, truth in rows:
            keep = accept(q, donor, group)
            cells[word, q][0] += keep * int(vote[q, group] == truth)
            cells[word, q][1] += keep
        return (
            sum(c[0] for c in cells.values()),
            sum(c[1] for c in cells.values()),
        ), cells

    full, _ = score(lambda *args: 1)
    before, by_cell = score(lambda q, donor, group: int(donor in ("25", "27")))
    assert full == (12, 16) and before == (6, 8)
    assert all(n == 1 for _, n in by_cell.values())
    for choice in product((0, 1), repeat=4):
        # Every possible deterministic upstream selection, even given the donor.
        (correct, total), _ = score(lambda q, d, group: choice[DONORS.index(d)])
        assert correct * 4 == 3 * total
    # Cofactors of a physical donor are one determined bit and one fair bit.
    for donor in DONORS:
        pairs = [
            Counter(t for _, qq, d, _, t in rows if d == donor and qq == q)
            for q in range(2)
        ]
        assert sorted(max(v.values()) for v in pairs) == [1, 2]

    def after(q, donor, group):
        return int(group == ("5",) if q == 0 else group != ("5",))

    late, late_cells = score(after)
    mixed, mixed_cells = score(lambda q, d, group: 1 + 15 * after(q, d, group))
    assert late == (7, 8) and mixed == (117, 136)
    assert all(n > 0 for _, n in mixed_cells.values())
    assert (4 * F(117, 136) - 2) ** 2 > 2 and 4 * F(117, 136) > 2
    # The optimal post-query efficiency curve accepts outcome groups in order
    # of their success, using a random fraction of the boundary group if needed.
    segments = Counter()
    for v in counts.values():
        segments[F(max(v.values()), v.total())] += v.total()
    assert sorted(segments.items(), reverse=True) == [
        (1, 4),
        (F(3, 4), 4),
        (F(2, 3), 6),
        (F(1, 2), 2),
    ]
    # Equal acceptance by all four poles in a given query imposes linear
    # constraints on the acceptance probability per reported signature.
    for partition in groups:
        coeff = [
            [sum(DONORS[i] in group for i in pair) for group in partition]
            for _, pair in POLES
        ]
        diff = [[a - b for a, b in zip(s, coeff[0], strict=True)] for s in coeff[1:]]
        # Since every row annihilates the constant vector, rank n-1 forces
        # equally frequent selection of *all* outcome groups on this query.
        assert (
            all(sum(d) == 0 for d in diff) and vertex_rank(diff) == len(partition) - 1
        )
    return full, before, late, mixed, by_cell, late_cells, mixed_cells, closes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    full, before, late, mixed, _, _, mix_cells, clocks = audit()
    print("Correct/accepted on 16 enrolled offers:", full, before, late)
    print(
        "Outcome-selected plus one unconditional copy per sixteen:",
        mixed,
        "on 256 offers",
    )
    for word, _ in POLES:
        print(
            word,
            [mix_cells[word, q] for q in range(2)],
            "correct, accepted per 32 offers at each query",
        )
    print("Station 12 closing credits:", clocks)
