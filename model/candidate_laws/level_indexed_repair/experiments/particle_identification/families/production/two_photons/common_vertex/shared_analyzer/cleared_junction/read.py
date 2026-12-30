"""Read the common junction, its blind probe, its held neighbour and the matched blanks."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
if (HERE.parent / "releases.json.gz").is_file():
    BASE = HERE.parent
else:
    WS = next(p for p in HERE.parents if (p / "reverse-engineering-reality").is_dir())
    BASE = (
        WS
        / "reverse-engineering-reality/model/candidate_laws/level_indexed_repair/experiments/particle_identification/families/production/two_photons/common_vertex/shared_analyzer"
    )
G = run_path(str(BASE / "read.py"))


def decode(w):
    return list(bytes.fromhex(w))


def bilateral(words, chart):
    issue, receipt = Counter(), Counter()
    for home, w in words.items():
        u = int(home)
        out, inn = chart[home]
        for v in decode(w):
            assert v < 6
            if v < 3:
                issue[u, out[v]] += 1
            else:
                receipt[inn[v - 3], u] += 1
    assert issue == receipt
    return issue


def check():
    archive = json.loads(gzip.decompress((HERE / "returns.json.gz").read_bytes()))
    chart, books = archive["chart"], archive["cases"]
    panel = G["load"](BASE / "releases.json.gz")
    original = G["load"](G["VERTEX"]["standard"]["PAIRED"] / "books.json.gz")
    weights = G["VERTEX"]["signed"]["effective_meter"](original["sites"][:12])[6:]
    held = {
        k: c
        for k, c in panel["cases"].items()
        if {weights[j] for j in c["ends"]} == {-1, 1}
    }
    assert len(held) == 63 and held.keys() == books.keys()
    changed = Counter()
    classify = defaultdict(set)
    counts = Counter()
    for k, c in held.items():
        ids = c["ends"]
        a, b = [panel["paths"][i] for i in ids]
        h = next(u for u in a if u in b)
        pl, pr = a.index(h), b.index(h)
        assert a[pl:] == b[pr:]
        differ = set(a[:pl] + b[:pr])
        here = str(h)
        for drive, trial in c["responses"].items():
            x, y = [s["release"] for s in trial["shots"]]
            bilateral(x, chart)
            bilateral(y, chart)
            stations = set(x) | set(y)
            dirs = {int(u) for u in stations if x.get(u) != y.get(u)}
            assert dirs == differ | {h}
            doors = set()
            for u in stations:
                left, right = decode(x.get(u, "")), decode(y.get(u, ""))
                dl = sum(v < 3 for v in left)
                dr = sum(v < 3 for v in right)
                # One grant at the selected catcher; both branches started with
                # identical stocks and ready doors after the source and drive.
                assert ((int(u) == a[0]) + len(left) - 2 * dl) == (
                    (int(u) == b[0]) + len(right) - 2 * dr
                )
                if (dl - dr) % 3:
                    doors.add(int(u))
            assert doors == differ
            changed[len(differ)] += 1
            partial = []
            respond = []
            for ix, path in zip(ids, (a, b), strict=True):
                row = books[k][f"pair/{drive}/{ix}"]
                assert row == books[k][f"fresh/{drive}/{ix}"]
                halted, full, ready = row
                pays = bilateral(halted, chart)
                assert sum(pays.values()) == 1
                ((sender, neighbour),) = pays
                assert sender == h and ready == [neighbour]
                bilateral(full, chart)
                pulses = decode(full[here])
                assert pulses[:1] == decode(halted[here])
                refund = len(pulses) > 1
                assert len(pulses) == (3 if refund else 1)
                if refund:
                    assert chart[here][1][pulses[1] - 3] == neighbour and pulses[2] < 3
                assert refund == (neighbour not in path[: path.index(h)])
                classify[h, refund].add(weights[ix])
                counts[weights[ix], refund] += 1
                partial.append(halted)
                respond.append(refund)
            assert partial[0] == partial[1] and respond[0] != respond[1]
    assert changed == {7: 99, 17: 90}
    assert counts[1, True] == 84 and counts[-1, True] == 105
    assert len(classify) == 6 and all(len(x) == 1 for x in classify.values())
    print(
        "63 meetings × 3 drives: all 189 junction comparisons distinct after free clearance, identical on the first probe issue."
    )
    print(
        "All 378 complete probe books match fresh grants. The refund marks +1 on 28 and -1 on 35 of the 63 meetings per drive."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
