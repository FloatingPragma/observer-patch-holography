"""Read the delayed tests from both endpoints. No simulator needed."""

from collections import Counter
from itertools import product, combinations
from pathlib import Path
from runpy import run_path
from json import loads

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "acquire.py"))
Q, F, E, C = (R[w] for w in ("Q", "F", "E", "C"))
U, P, S, A = (R[w] for w in ("U", "P", "S", "A"))
DIGEST = "170e68e916d9d80de26ab45832f6aac976033ecabaf968f8ed1b64a5b2e96f1b"
MATCHED = ((0, 1), (3, 1), (5, 1), (6, 1), (3, 0))


def read(path, digest):
    raw = R["decompress"](path.read_bytes())
    assert R["sha256"](raw).hexdigest() == digest
    return loads(raw)


def check_test(name, run, free, chart):
    cuts, early, final = run
    base = (U, S, A) if name == "Y" else (U, A)
    members = list(dict.fromkeys([*base, *(v for w in base for v in chart[w][0])]))
    books = {w: bytes.fromhex(b) for w, b in zip(members, final, strict=True)}
    schedule = (
        ((6, P, A), (7, P, S))
        if name == "Y"
        else ((6, P, A), (6, S, A), (7, P, A), (7, S, A))
    )
    prior = dict.fromkeys(members, b"")
    for j, ((n, clock, buyer), (lengths, tickets)) in enumerate(
        zip(schedule, cuts, strict=True)
    ):
        working = {w: books[w][:l] for w, l in zip(members, lengths, strict=True)}
        assert all(
            len(working[w]) == l and working[w].startswith(prior[w])
            for w, l in zip(members, lengths, strict=True)
        )
        if not j:
            assert all(free[w].startswith(b) for w, b in working.items() if w in free)
        slot = 3 + chart[U][1].index(clock)
        assert (
            working[U].count(slot) == n
            and slot
            in working[U][max(i for i, v in enumerate(working[U]) if v < 3) + 1 :]
        )
        order = (buyer, U) if name == "reverse" else (U, buyer)
        for w, ticket in zip(order, tickets, strict=True):
            if w == U:
                assert ticket
            else:
                spendable = len(working[w]) - 2 * C["issues"](working[w])
                assert spendable >= 0 and bool(ticket) == (spendable > 0)
            if ticket:
                F["check_ticket"](ticket, w, chart, working, books)
        prior = working
    assert [prior[w].hex() for w in members] == early
    word = F["clock"](books[U], chart, U, A, P, S)[0]
    return word[2:], books[U]


def distinguish(quiet, other):
    # An equal number of forward steps must give different deterministic reports.
    assert quiet == "2010" * 4 and other == "20201010" * 2
    starts = [(arm, n, quiet) for arm in MATCHED for n in range(4)]
    starts += [((1, 1), n, other) for n in range(8)]
    cases = Counter()
    for (a, j, q), (b, k, r) in combinations(starts, 2):
        if j == k and a in MATCHED and b in MATCHED:
            assert a != b and j < 4
            cases["tags"] += 1
        else:
            assert any(p != s for p, s in zip(q[j:], r[k:]))
            cases["jobs"] += 1
    assert cases == {"jobs": 338, "tags": 40}
    return cases


def main():
    rows = read(R["FILE"], DIGEST)
    quiet = R["quiet"]()
    assert [(r[1], r[3], r[5]) for r in rows] == list(
        product((False, True), quiet, (0, 1))
    )
    ref = {(r[1], r[3], r[5]): r for r in read(Q["FILE"], Q["DIGEST"])}
    first = F["read"]("first_job", "C")
    mixed = F["read"]("mixed_job", "mixed")
    J = run_path(str(R["LAB"] / "joint_choices.py"))
    chart, _, roster = E["panel"](202, 0)
    other = Q["B"]["read"](E["load"]())
    for rev in (False, True):
        base = J["check"]((202, rev, 0), first, mixed)
        assert set(base) == set(quiet)
        counts = Counter()
        tags = set()
        changed = []
        for lv, b, pr, i, mode, o, before, price, purchase, final, tests in rows:
            if b != rev:
                continue
            assert (lv, pr, mode, price) == (202, 0, "base", 2 - o)
            opening = C["pages"](roster, before)
            sale = C["after"](roster, opening, purchase)
            free = C["after"](roster, opening, final)
            for pages in opening, sale, free:
                C["check_books"](chart, pages)
            assert C["issues"](sale[65163]) == 1
            x, y, reverse = tests
            assert x[0][0][1] == y[0][0][1]
            (wx, _), (wy, _), (_, control) = [
                check_test(name, test, free, chart)
                for name, test in zip(("X", "Y", "reverse"), tests, strict=True)
            ]
            answer = str(int(wx[1] != wx[3])) + wy[4]
            counts[o, answer] += 1
            assert free[U].startswith(control)
            if o:
                assert answer == base[i], (i, answer, base[i])
                assert control == bytes.fromhex(first[(202, rev, 0, i, "")][0][2][0])
            elif answer != "01":
                changed.append(i)
            if i not in Q["CASES"]:
                continue
            old = ref[rev, i, o]
            assert old[6:10] == [before, price, purchase, final]
            if (i, o) not in MATCHED:
                continue
            assert answer == ("01" if not o else base[i])
            groups = Q["B"]["groups"](free[U])
            passive = "".join(
                str(Q["B"]["tickets"](chart, U, free, sample, groups[17 + j][-1]))
                for j, sample in enumerate(old[10][2])
            )
            assert passive == "2010" * 4
            pair = []
            for j in (0, 2):
                previous = old[10][0][0][j][1][0][1]
                ticket = x[0][j][1][1]
                assert ticket == (
                    None
                    if previous is None
                    else previous[:4] + [n + 3 for n in previous[-2:]]
                )
                pair.append(tuple(ticket) if ticket else None)
            tags.add(tuple(pair))
            print(i, o, answer, pair)
        assert len(tags) == 5
        assert changed == [15, 29] and counts[0, "01"] == 35 and counts[0, "00"] == 2
        print(
            rev, counts, changed, distinguish(passive, other[202, rev, 0, 1, "base", 1])
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
