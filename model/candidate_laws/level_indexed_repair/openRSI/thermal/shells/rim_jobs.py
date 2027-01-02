"""Crossing balances and conditional record partitions for RIM_JOBS.md."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DISKS = run_path(str(HERE / "joint_disks.py"))
LAB = DISKS["LAB"]
READERS = {720, 1354, 1854, 2136}


def crossings(books, disk, inner, links, rev):
    words = []
    balance = 0
    for u in sorted(inner):
        slots = sorted(links[u], reverse=rev)
        row = []
        for w in books.get(u, b""):
            v = links[u][w] if w < 3 else slots[w - 3]
            if v not in disk:
                row.append(w)
                balance += 1 if w < 3 else -1
        if row:
            words.append((u, bytes(row)))
    return tuple(words), balance


def panel(rows, links, rev, groups, index):
    cases = list(rows)

    def expected(n):
        return DISKS["expected"](cases, n)

    for_all = DISKS["partition"]

    def read(region):
        return for_all(
            tuple((u, w) for u, w in sorted(book.items()) if u in region)
            for book in rows.values()
        )

    def changes(region, i, j):
        return {u for u in region if rows[i].get(u) != rows[j].get(u)}

    exterior = set(links) - set.union(*groups)
    assert READERS <= exterior and read(READERS) == expected(8)
    if index <= 1:
        assert read({720, 1354, 2136}) == expected(8)
        assert changes(exterior, (0, 0, 2), (0, 1, 2)) == {720, 807, 809, 898, 900}
        if not index:
            assert changes(exterior, (0, 0, 2), (1, 0, 2)) == {1354, 1475, 1598}
            assert changes(exterior, (0, 0, 2), (0, 0, 5)) == {1854, 2136}
        else:
            assert changes(exterior, (0, 1, 2), (1, 0, 2)) == {1354, 1475}
    else:
        assert read({1854, 2136}) == expected(8)
        assert changes(exterior, (1, 0, 2), (1, 1, 2)) == {1854, 1995, 2138}
    if index:
        assert changes(exterior, (0, 0, 5), (0, 1, 5)) == {2136}

    for j, disk in enumerate(groups):
        inner = {u for u in disk if set(links[u]) - disk}
        outer = {v for u in disk for v in links[u]} - disk
        assert len(inner) == 51 and len(outer) == 54
        assert not disk & {2136, 1854, 3647, 1354, 720, 1475}
        assert read(outer) == read(set(links) - disk) == expected(8)
        assert read(disk) == expected(DISKS["SLOTS"][index][j])
        assert read(disk | outer) == read(set(links)) == expected(10)
        filled = {1350, 1852}
        if index and j != 2:
            filled.add(1130)
        if index and j == 1:
            filled.add(582)
        stats = []
        for (y, z, m), book in rows.items():
            words, flux = crossings(book, disk, inner, links, rev)
            stats.append(words)
            assert flux + len(filled) == y + z
            for u in disk:
                net = sum(1 if w >= 3 else -1 for w in book.get(u, b""))
                assert net + (u == 1350) * y + (u == 1852) * z == int(u in filled)
            if not index and not y:
                changed = changes(set(links), (0, z, m), (1, z, m))
                assert changed == {1350, 1471, 1354, 1475, 1598}
                if j != 1:
                    assert changed & inner == {1350} and changed & outer == {1471}
                    assert set(links[1350]) - disk == {1471}
                    assert set(links[1471]) & disk == {1350}
        code = (4, 8, 7, 7, 7)[index] if j == 1 else 8
        assert for_all(stats) == expected(code)
        print(
            rev,
            DISKS["LOADS"][index],
            j,
            "net added",
            sorted(filled),
            "crossing classes",
            code,
        )


def check():
    LAB["records"]()
    old = LAB["archive"]("outside_work.json.gz", LAB["EXP"]["DIGEST"])
    new = LAB["archive"]("job_count.json.gz", LAB["DIGEST"])
    _, links, *_ = LAB["EXP"]["LAB"]["A"]["load"]()
    groups, _ = LAB["EXP"]["A"]["regions"](links)
    job = LAB["FACES"]["job"]
    for (rev, survey), (priority, cases) in zip(old, new, strict=True):
        assert rev == priority
        for index in range(len(DISKS["LOADS"])):
            rows = {}
            for i, branches in cases:
                g, m = divmod(i, 7)
                y = job(survey[7 * g + 1][1][-1:], 1350, 1471, links, rev)
                z = job(survey[7 * g][1][-1:], 1852, 1719, links, rev)
                extra = branches[index - 1] if index else []
                rows[y, z, m] = DISKS["merge"](survey[i][1] + extra)
            assert len(rows) == 16
            panel(rows, links, rev, groups, index)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
