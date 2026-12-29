"""Independently compare bilateral route words and extract four local orders per leg."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decoded(raw, roster):
    pages = {}
    for station, word in raw.items():
        u = int(station)
        pages[u] = []
        for value in bytes.fromhex(word):
            assert 0 <= value < 6
            k = value % 3
            n = roster[station][int(value >= 3)][k]
            assert n is not None
            pages[u].append((u, n) if value < 3 else (n, u))
    return pages


def predicted(edges):
    pages = defaultdict(list)
    for a, b in edges:
        pages[a].append((a, b))
        pages[b].append((a, b))
    return dict(pages)


def verify_leg(raw, roster, paths, fast):
    p, q, first = paths
    read = decoded(raw, roster)
    starts, tails, relays = [], [], []
    for path, near in ((p, q[-1]), (q, p[-1])):
        source = path[0]
        assert len(path) == len(set(path)) and near not in path
        doors = roster[str(source)][0]
        k = doors.index(path[1])
        h = doors.index(near)
        starts.append((source, path[1]))
        tails.extend((source, doors[(k + i) % 3]) for i in range(1, 1 + (h - k) % 3))
        assert tails[-1] == (source, near)
    for path in [p, q] if first == 0 else [q, p]:
        relays.extend(zip(path[1:-1], path[2:], strict=True))
    assert read == predicted(starts + ((relays + tails) if fast else (tails + relays)))
    # Read the test itself from each individual station, without global dates.
    for path, other in ((p, q), (q, p)):
        s, near, far = path[0], other[-1], path[-1]
        assert read[s].index((s, path[1])) < read[s].index((s, near))
        near_mark = (other[0], far)
        far_mark = (path[-2], far)
        assert read[far] == ([far_mark, near_mark] if fast else [near_mark, far_mark])
    return sum(len(v) for v in read.values()) // 2


def main():
    assert __debug__
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    plans = json.loads((HERE / "routes.json").read_text())
    for mount, g in sorted(data.items()):
        level, i = mount.split("/")
        base = old[level]["rows"][i]
        ps = plans[mount]
        o, x, w2, w3, w4, y = g["cycle"]
        assert [[(s[0], s[-1]) for s in p[:2]] for p in ps] == [
            [(x, w4), (y, w2)],
            [(w2, y), (w4, x)],
        ]
        keys = {
            f"{s}/{e}/{n}/{off}/{fast}"
            for s in (0, 1)
            for e in (0, 1)
            for n in (0, 1)
            for off, fast in ((0, 0), (0, 1), (1, 0))
        }
        assert set(g["trials"]) == keys
        lengths = None
        pilot_books = {}
        for key, trial in g["trials"].items():
            second, early, on, off, fast = map(int, key.split("/"))
            ref = base["cases"][f"{second}/{early}/{on}"]
            assert all(trial[n] == ref[n] for n in ("prior", "prep", "science"))
            stages = trial["phases"]
            if off:
                assert stages == [{}] and not trial["capacity"]
                continue
            assert pilot_books.setdefault(fast, stages) == stages
            controls = [
                verify_leg(raw, g["roster"], p, fast)
                for raw, p in zip(stages[::2], ps, strict=True)
            ]
            assert lengths in (None, controls)
            lengths = controls
            assert len(stages[1]) == len(g["primer"])
            for u, book in zip(g["primer"], stages[1], strict=True):
                words = decoded(book, g["roster"])
                assert len(words[u]) == 1 and words == predicted(words[u])
            assert set(map(int, trial["capacity"])) == {w2, w4}
            for u in (w2, w4):
                words = decoded(trial["capacity"][str(u)], g["roster"])
                assert (
                    len(words[u]) == 2
                    and words == predicted(words[u])
                    and all(a == u for a, _ in words[u])
                )
                assert (
                    list(
                        filter(
                            lambda edge: edge[0] == u,
                            decoded(stages[2], g["roster"])[u],
                        )
                    )
                    == words[u]
                )
            if not fast:
                ctl = g["trials"][f"{second}/{early}/{on}/0/1"]
                for left, right in zip(stages[::2], ctl["phases"][::2], strict=True):
                    one, two = decoded(left, g["roster"]), decoded(right, g["roster"])
                    assert {v: sorted(w) for v, w in one.items()} == {
                        v: sorted(w) for v, w in two.items()
                    }
        via_w3 = sum(w3 in path[1:-1] for stage in ps for path in stage[:2])
        if level == "202":
            assert via_w3 == 2 and len(g["primer"]) == 3
            assert all(w3 in p[0][1:-1] for p in ps)
        else:
            assert via_w3 == 1 and not g["primer"]
        print(
            f"{mount}: {len(keys)} trial cuts; {lengths} payments outward/return; "
            f"{len(g['primer'])} paid alignment turns; {via_w3} of four far routes witnessed at W3."
        )
    # If r=sqrt(t/s) lies in (1,sqrt(3)], (1+r)/sqrt(1+r^2) is
    # decreasing because its derivative is (1-r)/(1+r^2)^(3/2).
    # At sqrt(3), its exact value is (1+sqrt(3))/2.
    print(
        "Each stalled-guide round has four near-first receipt pairs, "
        "each prompt-guide round four far-first pairs with identical paid edges."
    )


if __name__ == "__main__":
    main()
