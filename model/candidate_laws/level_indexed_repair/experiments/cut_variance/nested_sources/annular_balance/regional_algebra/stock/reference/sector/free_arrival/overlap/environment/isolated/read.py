"""The exterior preparation is fixed. Read the order of two marks and a change of sender."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
R = P["R"]
load = R["load"]
ARMS = ("1/3", "2/3")


def census(sources, inside, native, starts):
    """Select pairs on prior exterior books only. Count later changes separately."""

    def exterior(row):
        return tuple(sorted((h, v) for h, v in row.items() if int(h) not in inside))

    changes = Counter()
    settings = Counter()
    for seed, panel in native.items():
        groups = defaultdict(list)
        assert set(panel) == set(R["KEYS"])
        for j in panel:
            groups[exterior(sources[seed]["arms"][j]["source"])].append(j)
        later = {}
        for group in groups.values():
            for a, b in combinations(group, 2):
                settings[seed] += 1
                for j in a, b:
                    if j not in later:
                        assert set(panel[j]) == starts
                        later[j] = {m: exterior(w) for m, w in panel[j].items()}
                for m in starts:
                    if panel[a][m] == panel[b][m]:
                        changes["same"] += 1
                    elif later[a][m] == later[b][m]:
                        changes["inner"] += 1
                    else:
                        changes["exterior"] += 1
    assert len(native) == 16 and settings.total() == 138 and settings["1522"] == 0
    assert changes == Counter(same=3136, inner=1586, exterior=798)
    print(settings.total(), "matched pairs", changes)


def compare(a, b):
    """Signed residual counts for sites, directed legs and turns."""

    def tally(path, n):
        return Counter(zip(*(path[i:] for i in range(n))))

    result = []
    for n in (1, 2, 3):
        x, y = tally(a, n), tally(b, n)
        result.append(((x - y).total(), (y - x).total()))
    return result


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    sink = geo["sink"]
    cuts = list(run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, sink))
    inside, rim = cuts[8]
    starts = {str(v) for _, v in rim}
    assert len(starts) == 40 and len(sites) - len(inside) == 6281
    assert {45, 93, 95}.isdisjoint(inside)
    sources = load(R["FRESH"] / "books.json.gz")
    original = load(HERE.parent / "all.json.gz")
    census(
        sources,
        inside,
        original | load(HERE.parent / "rim/held.json.gz")["books"],
        starts,
    )

    def inputs(w):
        return tuple(v for v in w if v & 7 >= 3)

    def payers(h, w):
        return tuple(sites[h]["priority"][(v & 7) - 3] for v in inputs(w))

    contacts = {
        u: [
            (v, None if v == sink else 3 + sites[v]["priority"].index(u))
            for v in cfg["near"]
        ]
        for u, cfg in sites.items()
    }
    # Predict the complete tagged books from earlier issues.
    forecast = {}
    for key, bill in zip(ARMS, (681, 702), strict=True):
        before = sources["1520"]["arms"][key]["source"]
        R["prior"]["audit_source"](key, before, sites, sink)
        assert (
            sum((v & 7) < 3 for w in before.values() for v in bytes.fromhex(w)) == bill
        )
        phase = P["prepare"](1520, before)
        for m in starts:
            modes = ("tags", "reverse", "swap", "silent") if m == "95" else ("tags",)
            for mode in modes:
                current = {h: v & 231 for h, v in phase.items()}
                if mode != "silent":
                    for h, bit in ((45, 1), (93, 2)):
                        current[h] |= (3 - bit if mode == "swap" else bit) << 3
                forecast[key, m, mode] = P["release"](int(m), current, contacts, sink)
    data = load(HERE / "marks.json.gz")
    got = {
        (k, m, mode): {int(h): bytes.fromhex(w) for h, w in book.items()}
        for k, rows in data.items()
        for m, panel in rows.items()
        for mode, book in panel.items()
    }
    assert forecast == got and len(got) == 86
    for (k, m, _), book in got.items():
        assert {
            str(h): bytes(w & 231 for w in tape).hex() for h, tape in book.items()
        } == {
            h: bytes(w & 231 for w in bytes.fromhex(tape)).hex()
            for h, tape in original["1520"][k][m].items()
        }
    paths = []
    for k in ARMS:
        nine = k == ARMS[0]
        for mode in ("tags", "reverse", "swap", "silent"):
            b = got[k, "95", mode]
            assert payers(45, b[45])[0] == (66 if nine else 26)
            assert payers(93, b[93])[0] == 64
            assert payers(95, b[95]) == (66, 126, 128) * (2 if nine else 1)
            assert [v & 7 for v in b[95] if v & 7 < 3][:4] == [0, 1, 2, 0]

            def tags(h):
                flags = tuple((w >> 3) & 3 for w in inputs(b[h]))
                if mode == "swap":
                    return tuple(3 - z if z in (1, 2) else z for z in flags)
                return flags

            if mode == "silent":
                assert all(not any(tags(h)) for h in (45, 93, 95))
                continue
            assert (tags(45)[0], tags(93)[0]) == ((2, 0) if nine else (0, 1))
            assert tags(95) == ((2, 2, 2, 3, 3, 3) if nine else (3, 3, 3))
        p = [95] + [
            v for _, v, _ in R["R"]["trace"](data[k]["95"]["tags"], 95, sites, sink)
        ]
        i = p.index(45)
        j = p.index(95, i + 1)
        assert (i, j) == ((84, 492) if nine else (12, 90))
        assert p[i + 1] == 26 and p[1] == 66
        paths.append(p[: j + 1])
    a, b = paths
    assert compare(a, b) == [(402, 0), (402, 0), (423, 21)]
    assert compare(a[84:], b[12:]) == [(330, 0), (330, 0), (346, 16)]
    assert compare(a[:85], b[:13]) == [(72, 0), (73, 1), (76, 4)]
    print(len(got), "marked and control trials. Mark of 45 at 95 on receipts 4 and 1.")


if __name__ == "__main__":
    check()
