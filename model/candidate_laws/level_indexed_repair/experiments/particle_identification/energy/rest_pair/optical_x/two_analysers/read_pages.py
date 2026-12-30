"""Recover the signed pages on the original menu from matched payment books."""

from collections import Counter, defaultdict
from copy import deepcopy
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LIMIT = run_path(str(HERE / "dimension.py"))
OPT = LIMIT["READER"]
OLD = run_path(str(HERE / "originals/read.py"))
Home = OLD["Home"]
X = OPT["X"]


def read_source(row, optical, source):
    ink = {b[0]: source & (1 << j) for j, b in enumerate(optical["src"])}
    for j, tree in enumerate(optical["gates"]):
        for branch, mask in zip(tree, OPT["PALETTES"][j % 2], strict=True):
            ink[branch[0]] = mask
    assert {str(u): mark for u, mark in ink.items() if mark} == row["ink"]
    prefix = defaultdict(Home, {u: Home(mark) for u, mark in ink.items()})
    births = OLD["advance"](prefix, row["head"])
    first = optical["first"]
    assert prefix[1940].mask == source and prefix[first] == prefix[X] == Home()
    assert row["pages"].keys() == optical["rows"].keys()
    results = {}
    for key, trial in optical["rows"].items():
        pages = row["pages"][key]
        books = trial["books"]
        local = {int(u): deepcopy(prefix[int(u)]) for u in books}
        later = OLD["advance"](local, books)
        assert pages.keys() == {str(first), str(X)}
        ends = []
        for u in (first, X):
            h = local[u]
            assert h.credit == 1 and h.debit == int(u == first)
            assert pages[str(u)] == {str(k): v for k, v in h.pages.items()}
            for mark, address in h.pages.items():
                author = tuple(address)
                assert (later.get(author) or births[author])[-1] == mark
            ends.append((books[str(u)], tuple(sorted((k, *v) for k, v in h.pages.items()))))
        results[tuple(map(int, key.split("/")))] = tuple(ends)
    return results


def compare(panel, signatures):
    groups = defaultdict(list)
    first, blank, remote = {}, {}, {}
    for (s, p), signature in signatures.items():
        groups[p, signature].append(s)
        first[s, p], = {panel[s][p, q][0] for q in LIMIT["SETTINGS"]}
        blank[s, p] = panel[s][p, 0][1]
        remote[s, p] = tuple(panel[s][p, q][1] for q in LIMIT["SETTINGS"])
    resolved = Counter()
    for (p, _), sources in groups.items():
        if p == 0:
            assert len(sources) == 1
            continue
        a, b = sorted(sources, key=int.bit_count)
        counts = tuple(s.bit_count() for s in (a, b))
        if counts == (1, 1):
            expected = False
        elif counts == (1, 3):
            expected = True
        else:
            assert counts == (3, 3)
            expected = p not in (3, 12)
        assert first[a, p][0] == first[b, p][0] and blank[a, p][0] == blank[b, p][0]
        assert [r[0] for r in remote[a, p]] == [r[0] for r in remote[b, p]]
        for readings in (first, blank, remote):
            assert (readings[a, p] != readings[b, p]) == expected, (a, b, p)
        resolved[counts, expected] += 1
    assert resolved == {((1, 1), False): 6, ((1, 3), True): 12,
                        ((3, 3), True): 4, ((3, 3), False): 2}
    # Each view partitions the same 56 preparations identically, even though
    # the local authors on a freshly written two-mark page can differ.
    triples = {(first[k], blank[k], remote[k]) for k in first}
    assert len(triples) == 24
    for readings in (first, blank, remote):
        assert len(set(readings.values())) == 24
        assert len({readings[s, 0] for s in LIMIT["SOURCES"]}) == 8
        multiplicity = Counter()
        for p in LIMIT["SETTINGS"]:
            multiplicity |= Counter(readings[s, p] for s in LIMIT["SOURCES"])
        assert Counter(multiplicity.values()) == {1: 16, 2: 8}
    assert len({(remote[k], signatures[k]) for k in first}) == 24
    return resolved, (len(triples), sum(multiplicity.values()))


def check():
    rows = OPT["load"](HERE / "pages.json.gz")
    optical = OPT["load"](HERE / "books.json.gz")
    assert rows.keys() == optical.keys()
    reports = []
    for sense in (-1, 1):
        panel = {}
        for source in LIMIT["SOURCES"]:
            k = f"{sense}/{source}"
            panel[source] = read_source(rows[k], optical[k], source)
        answers = LIMIT["answers"](optical, sense)
        full, _ = LIMIT["count"](answers)
        reports.append(compare(panel, full))
    assert reports[0] == reports[1]
    return reports[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check())
