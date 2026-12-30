"""Independently score both face instruments, the passed word and the buyer's bill."""

from collections import Counter, defaultdict
from itertools import pairwise, product
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "mass_support/one_grant"
SPHERE = run_path(str(HERE.parents[2] / "levels.py"))
ONE = run_path(str(BASE / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    data = load(HERE / "books.json.gz")
    old = load(BASE / "level202.json.gz")
    roots = ONE["roots"]()
    ring, stem, face, end = (data[k] for k in ("ring", "stem", "face", "end"))
    sensors = ring + face
    assert ring == old["names"][:6] and stem[0] == old["names"][6]
    assert face[0] == stem[-1] and len(set(ring + stem + face[1:] + [end])) == 16
    chart = {int(k): v for k, v in data["chart"].items()}
    for u, (doors, slots) in chart.items():
        assert doors == [SPHERE["door"](202, u, k)[0] for k in range(3)]
        assert set(slots) == {v for v in doors if not SPHERE["drains"](202, v)}

    def check_report(u, pay, receipt):
        assert pay % 8 < 3
        v = chart[u][0][pay % 8]
        if receipt is None:
            assert SPHERE["drains"](202, v)
        else:
            assert 3 <= receipt % 8 < 6 and receipt // 8 == pay // 8
            assert chart[v][1][receipt % 8 - 3] == u
        return v

    def fields(reports):
        assert len(reports) == 12
        assigned = {}
        for u, (pay, rx) in zip(sensors, reports, strict=True):
            check_report(u, pay, rx)
            assigned[u] = pay % 8
        result = []
        for loop in (ring, face):
            value = 0
            for i, u in enumerate(loop):
                row = chart[u][0]
                before = row.index(loop[i-1])
                after = row.index(loop[(i+1) % 6])
                assert (after-before) % 3 == 1
                value += int(before < assigned[u]) - int(after < assigned[u])
            result.append(value)
        return result

    old_paths = {}
    for opening in (144, 146, 157, 232, 240):
        slot = old["runs"]["science-first"][6*opening + 5]
        hist, _ = ONE["book"](old["books"][slot], old["chart"], old["ticks"])
        _, labels = ONE["strand"](hist, roots[opening], 5)
        old_paths[opening] = [old["names"][j] for j in labels]
    direct, lap = old_paths[232], old_paths[144]
    assert direct[:-1] == lap[:6] and set(direct) == set(lap)
    assert lap[5:12] == ring + [ring[0]]
    assert [i for i in range(6) if roots[232][i] != roots[144][i]] == [0]

    results = {}
    downstream_books = {}
    opening_faces = {}
    for row in data["runs"]:
        key = tuple(row[k] for k in ("opening", "turn", "ink", "reverse", "launch"))
        opening, turn, ink, _, launch = key
        assert key not in results
        arm = [face[(i*turn) % 6] for i in (1, 2, 3)]
        path = stem + arm + [end]
        if launch == "source":
            path = old_paths[opening][:-1] + path
        elif launch == "dark":
            path = []
        else:
            assert launch == "outlet"
        # Reconstruct every owner's ordered receipt and issue bytes, including
        # the marks on each separate payment, from the reference flight.
        marks = defaultdict(int, zip(ring, data["pigments"][ink], strict=True))
        expected = defaultdict(bytearray)
        paid = Counter(pairwise(path))
        for u, v in pairwise(path):
            source_mask = marks[u]
            expected[u].append(8*source_mask + chart[u][0].index(v))
            expected[v].append(8*source_mask + 3 + chart[v][1].index(u))
            marks[v] |= source_mask
        assert row["tickets"] == {str(u): a.hex() for u, a in expected.items()}
        for u, menu, leave in zip(sensors, row["before"], row["after"], strict=True):
            issues = sum(n for (sender, _), n in paid.items() if sender == u)
            assert leave[0] % 8 == (menu[0] % 8 + issues) % 3
            assert leave[0] // 8 == marks[u]
        before, after = fields(row["before"]), fields(row["after"])
        delta = tuple(b-a for a, b in zip(before, after))
        for loop, change in zip((ring, face), delta, strict=True):
            flow = sum(paid[u,v]-paid[v,u] for u, v in pairwise(loop+[loop[0]]))
            assert change == -flow
        price, pay, rx = row["price"]
        check_report(end, pay, rx)
        assert pay // 8 == marks[end]
        assert price == ([8, 8, 0] if launch == "dark" else [8, 0])
        if launch == "source":
            assert delta == ((5 if opening == 232 else -1), -3*turn)
        else:
            assert delta == (0, -3*turn if launch == "outlet" else 0)
        results[key] = delta, row["tickets"].get(str(end)), row["price"]
        downstream_books[key] = {u: w for u, w in row["tickets"].items() if int(u) not in ring}
        opening_faces[key] = [report[0] % 8 for report in row["before"]]

    assert set(results) == set(product(old_paths, (-1, 1), data["pigments"],
                                       (False, True), ("source", "outlet", "dark")))
    for turn, ink, reverse in product((-1, 1), data["pigments"], (False, True)):
        def read(opening, launch="source"):
            return results[opening, turn, ink, reverse, launch]
        for opening in (144, 157):
            # Filed identically on every downstream beam byte and actual final price.
            direct = read(232)
            other = read(opening)
            assert direct[0][1] == other[0][1] and direct[1:] == other[1:]
            assert (downstream_books[232, turn, ink, reverse, "source"] ==
                    downstream_books[opening, turn, ink, reverse, "source"])
        for opening in old_paths:
            fixed = opening_faces[opening, turn, ink, reverse, "source"]
            changed = opening_faces[opening, -turn, ink, reverse, "source"]
            assert [s for s, a, b in zip(sensors, fixed, changed, strict=True) if a != b] == [face[0]]
            assert read(opening)[0][1] == read(opening, "outlet")[0][1]
        if ink == "single":
            assert (read(232)[1], read(240)[1], read(144)[1]) == ("0d","05","0d")
        if ink == "mixed":
            assert (read(232)[1], read(240)[1], read(146)[1]) == ("fd","cd","9d")
    print(f"{len(results)} clearances. Source face +5 or -1, output face +3 or -3.")
    print("Extra lap: same terminal word and one-grant bill on each analyzer setting.")
    print("A single planted bit separates the legacy pair. Equal visits erase its contrast.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
