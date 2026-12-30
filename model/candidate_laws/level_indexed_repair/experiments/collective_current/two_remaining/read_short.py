"""Check measured differences through the first additional issue beyond the origin."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
star = run_path(str(HERE / "star.py"))
short = star["rule"]


def read(file, expected):
    raw = gzip.decompress(file.read_bytes())
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def numbered(data):
    return {int(h): w for h, w in data.items()}


def cut_score(row, tails):
    near, past = numbered(row["near"]), numbered(row["before"])
    estimates = [short["forecast"](near, past, i) for i in (0, 1)]
    assert short["digest"](estimates) == row["forecast"] and estimates == row["words"]
    total = sum(len(w) // 2 for books in estimates for w in books.values())
    # Read actual changes independently. A missing block makes the ordinal
    # decoding ambiguous, so keep only fully occupied windows for tracking.
    dist = short["radii"](near)

    def decode(words):
        groups = {int(h): star["blocks"](w) for h, w in words.items()}
        return {h: seq for h, seq in groups.items() if len(seq) == min(8, 9 - dist[h])}

    a, b = map(decode, row["words"])
    assert len(star["blocks"](past[0])[-1]) == 2
    track, h = [], 0
    stop = "limit"
    for j in range(8):
        if h not in a or h not in b or j >= len(a[h]):
            stop = "coverage"
            break
        x, y = a[h][j], b[h][j]
        if len(x) == len(y) == 3:
            stop = "stored"
            break
        assert len(x) == 2 and len(y) == 3
        side, = {v & 7 for v in y} - {v & 7 for v in x}
        v = near[h][side]
        if v not in a or v not in b or j >= len(a[v]):
            stop = "coverage"
            break
        p, q = a[v][j], b[v][j]
        slot = 3 + sorted(u for u in near[v] if u >= 0).index(h)
        assert slot not in {x & 7 for x in p}
        assert slot in {x & 7 for x in q}
        if len(p) != 2 or len(q) != 3:
            stop = "other missing"
            break
        track.append(v)
        h = v
    v = track[0]
    # At the first receiver compare the two complete books through settlement.
    r = short["registers"](past[v])[0]
    assert (stop == "stored" and len(track) == 1) == (r > 0)
    for i, t in enumerate(tails):
        assert t[str(v)].startswith(row["words"][i][str(v)])
    left, right = [star["blocks"](t[str(v)]) for t in tails]
    assert left[0] == right[0][1:] and right[0][0] & 7 == 3
    assert (len(left[1]) == 3) == (r > 0)
    assert left != right
    missing = 0
    for j in range(0, min(len(left), len(right)) - 1, 2):
        if j and left[j] != right[j]:
            assert r > 0 and left[j][1:] == right[j] and left[j][0] & 7 == 3
            assert left[j + 1] == right[j + 1]
            assert sum(map(len, left[:j + 2])) == sum(map(len, right[:j + 2]))
            return total, track, stop, j // 2 + 1
        missing += 3 - len(left[j])
        assert max(len(left[j + 1]), len(right[j + 1])) <= 3
        if missing > r:
            assert r == 0 and j == 0 and left[1] == right[1][:-1]
            return total, track, stop, 1
        assert left[j + 1] == right[j + 1]
    raise AssertionError("unresolved at settlement")


def check_exit(row):
    near = numbered(row["near"])
    past = numbered(row["past"])
    ordinary = numbered(row["ordinary"])
    path, target = star["predict"](near, past, ordinary)
    assert [path, target] == row["plan"]
    assert isinstance(target, int) and target >= 0
    x, y = row["frames"]
    assert len(x) == len(y) == 2 * len(path)
    for h in near:
        pieces = [step[str(h)] for step in x]
        assert "".join(pieces) == ordinary[h]
        assert [bytes.fromhex(w) for w in pieces] == star["blocks"](ordinary[h])
    previous = None
    for j, holder in enumerate(path):
        i = 2 * j
        # Independently identify the current extra balance from paid books.
        for h in near[0]:
            plain, funded = (bytes.fromhex(z[i][str(h)]) for z in (x, y))
            assert all(v & 7 >= 3 for v in plain + funded)
            assert len(funded) - len(plain) == (holder == h) - (previous == h)
            assert [v for v in plain if v & 7 != 3] == [v for v in funded if v & 7 != 3]
            base, extra = (bytes.fromhex(z[i + 1][str(h)]) for z in (x, y))
            assert all(v & 7 < 3 for v in base + extra)
            if j == len(path) - 1 and h == holder:
                assert extra[:-1] == base and near[h][extra[-1] & 7] == target
            else:
                assert base == extra
        previous = holder
    incoming = [bytes.fromhex(z[-1][str(target)]) for z in (x, y)]
    assert len(incoming[1]) == len(incoming[0]) + 1
    k = row["priority"].index(path[-1]) + 3
    assert k not in [w & 7 for w in incoming[0]]
    assert [w for w in incoming[1] if w & 7 != k] == list(incoming[0])
    assert [w >> 3 for w in incoming[1] if w & 7 == k] == [bytes.fromhex(y[-1][str(path[-1])])[-1] >> 3]
    return len(path), path[0], path[-1], target


def audit():
    windows = read(short["FILE"], "49b9c0887422652d9f5c445002d1c60761d2977e0bd05958e5f997a2bfac4d17")
    tails = read(short["TAILS"], "18ec48c04c60725267c7bfa47c6131fc9091599a412df475d74df887fdf75267")
    stars = read(star["FILE"], "34fd8795af84de13a779d7d981d97f09740d87a01a9424607a36b7c2f38c96af")
    assert set(windows) == set(tails) == {f"{lv}/{s}" for lv, s in short["CASES"]}
    assert set(stars) == {f"{lv}/{s}" for lv, s in star["CASES"]}
    panel, detector = Counter(), Counter()
    for case, row in stars.items():
        level, seed = map(int, case.split("/"))
        held = seed >= 7492
        if "miss" in row:
            assert case == "1/7502" and row["miss"] == "width"
            detector[held, "miss"] += 1
            continue
        n, first, last, target = check_exit(row)
        detector[held, "cases"] += 1
        detector[held, "delayed"] += n > 1
        detector[held, "moved"] += first != last
        detector[held, "back"] += target == 0
        if not held:
            assert row["fingerprints"] == windows[case]["fingerprints"]
            total, track, stop, change = cut_score(windows[case], tails[case])
            assert track[0] == first
            assert change == next((i + 1 for i, v in enumerate(row["plan"][0])
                                   if v != first), 1)
            panel[level, "bytes"] += total
            panel[level, stop] += 1
            panel[level, "initially_stored"] += change > 1
        if level == 202:
            print(case, n, first, last, target)
    print(dict(panel))
    print(dict(detector))
    return panel, detector


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
