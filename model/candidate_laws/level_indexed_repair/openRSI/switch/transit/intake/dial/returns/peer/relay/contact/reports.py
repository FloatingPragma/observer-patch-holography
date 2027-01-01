"""Which future readings can 170 predict from its local credits?"""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE / "challenge.py"))
D = run_path(str(HERE.parents[3] / "radar" / "dispatch.py"))
N = Z["R"]["N"]
T = Z["T"]
P = Z["P"]
DIGESTS = {
    "extra": "df9e56a16a3778587fdf8e10782e05a5da63770bfa72bc5b59202a24e12b6368",
    "seventy_three": "d348780dd63f101b29d88003f300b3d82c0bfb50f3fd8d83b8390598f8a9be0c",
    "forward": "a0a9de302302eef3d6e3d58eb50ccf28c05975710719983059401fb4efd83747",
    "one139": "fc1d345d339d7aeb247de9391311a1f42398534207ae0b3dde9c1073f4857f64",
    "two139": "11c859bd71b81248217e347668dc5e98b7d7209edfa23c20a45964def5dae807",
    "double": "07bebe4ddf59b6bf65448b60999a1c5d24e3d0cffbd01bff6db30015eb257784",
}


def read(name):
    return T["F"]["archive"](HERE, name, DIGESTS[name])


def books(paired, subset=None):
    raw = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    rows = read("double" if paired else "extra")
    marks = read("two139" if paired else "one139")
    assert marks.keys() == rows.keys()
    for k, (_, regs) in rows.items():
        regs["170-139"] = marks[k]
    if not paired:
        for name, key in (("seventy_three", "170-73"), ("forward", "106-215")):
            marks = read(name)
            assert marks.keys() == rows.keys()
            for k, (_, regs) in rows.items():
                regs[key] = marks[k]
    for k, (entry, regs) in rows.items():
        if subset is not None and k not in subset:
            continue
        _, r = T["F"]["disclosed"]("plain/A/" + k, dict(entry, words={}), source)
        if k == "base":
            assert set(rows) == set(
                run_path(str(HERE / "extra.py"))["orders"](r["start"])
            )
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(b), ports)
            for u, b in entry["words"].items()
        }
        yield k, w, r, regs


def gaps(w, r):
    row = D["projection"](w, r)
    _, b, low, _ = row
    assert low[9] == 12 and D["minimum"](row, 46, 40, 105, 12, 30) > 0

    def date(j):
        u, v, s, t = b[j - 1]
        return 40 * j + 12 * (u + v) + 30 * (s + t)

    return date(3) - date(2), date(8) - date(3)


def prefix(word, n):
    # Stop on receipt n, before any following issue.
    end = [i for i, (inc, _) in enumerate(word) if inc][n - 1]
    return word[: end + 1]


def hearing(w, r, regs):
    marks = P["read"](w, r)
    return regs["106-131"]["131"][marks[-1][1] - 24]


def inputs(w, regs, early):
    end, peer, idx = (31, 75, (24, 29)) if early else (34, 73, (19, 26, 34))
    z = regs[f"170-{peer}"]["170"]
    return prefix(w[170], end - 16), tuple(z[i - 17] for i in idx)


PAIRS = (
    ("d176", "d223"),
    ("0", "50"),
    ("104", "272"),
    ("73", "d73"),
    ("d102", "d137"),
    ("69", "d69"),
)
MINIMUM = {
    ("112", "54"): (34,),
    ("137", "d221"): (22, 23, 24, 31, 32, 33),
    ("176", "223"): (35,),
    ("48", "50"): (29, 30, 31),
    ("73", "d223"): (25,),
}


def inspect(w, home, peer, end):
    idx = defaultdict(list)

    def ix(x, inc, y):
        k = x, inc, y
        if not idx[k]:
            idx[k] = [i for i, t in enumerate(w[x]) if t == (inc, y)]
        return idx[k]

    reached = {}
    marks = {}

    credits = []
    stop = ix(home, 1, peer)[end - 1]
    for j, (inc, v) in enumerate(w[home][: stop + 1]):
        if not inc:
            continue
        todo = [(home, j)]
        for x, last in todo:
            old = reached.get(x, -1)
            if old >= last:
                continue
            reached[x] = last
            for q in range(last, old, -1):
                cin, y = w[x][q]
                if cin:
                    rank = ix(x, 1, y).index(q)
                    todo.append((y, ix(y, 0, x)[rank]))
                    marks[x] = marks.get(x, 0) + 1
        credits.append(tuple(sorted(marks.items())))
    return credits


def ancestry(w, r, regs):
    """At each receipt take the latest reached credit for each potential peer."""
    opening = T["PEER"]["RAW"]["opening"]["A"]
    assert set(map(int, opening)) <= w.keys()
    ports = {int(u): v for u, v in r["roster"].items()}
    full = {
        u: N["S"]["answer"](u, bytes.fromhex(opening.get(str(u), "")), ports) + word
        for u, word in w.items()
    }
    stop = full[170].count((1, 135)) - w[170].count((1, 135)) + 8
    credits = list(map(dict, inspect(full, 170, 135, stop)[16:]))
    assert [c[170] for c in credits] == list(range(17, len(credits) + 17))
    profiles = {x: tuple(c.get(x, 0) for c in credits) for x in credits[-1] if x % 2}
    for name, reg in regs.items():
        if name.startswith("170-"):
            assert profiles[int(name[4:])] == tuple(reg["170"][: len(credits)])
    return profiles


def ratio_diff(a, b):
    return a[0] * b[1] != a[1] * b[0]


def unique(rows, profiles):
    candidates = None
    for i, j in PAIRS:
        assert rows[i][0] == rows[j][0] and ratio_diff(rows[i][2], rows[j][2])
        a, b = profiles[i], profiles[j]
        diff = {x for x in a.keys() | b.keys() if a.get(x) != b.get(x)}
        candidates = diff if candidates is None else candidates & diff
        print(i, j, sorted(candidates))
    assert candidates == {139}
    for (i, j), ds in MINIMUM.items():
        assert rows[i][0] == rows[j][0] and ratio_diff(rows[i][2], rows[j][2])
        assert (
            tuple(
                h
                for h, (a, b) in enumerate(zip(rows[i][1], rows[j][1], strict=True), 17)
                if a != b
            )
            == ds
        )
    table = {}
    for word, z, *answers in rows.values():
        key = word, tuple(x for i, x in enumerate(z, 17) if i in (25, 31, 34, 35))
        assert table.setdefault(key, answers) == answers
    assert len(table) == 46
    print("Distinct inputs at 170 with four reports from 139", len(table))


def relay(w, r, regs):
    assert [i for i, t in enumerate(w[215]) if t == (0, 170)][2] == 17
    assert r["start"]["215"][0] == 7
    assert sum(x for x, _ in w[215][:17]) == 9
    assert P["marked"](w, r, 170, 215)[2][:2] == (31, 28)
    assert [i for i, t in enumerate(w[170]) if t == (0, 131)][4] == 29
    assert P["marked"](w, r, 131, 170)[4][0] == 42
    assert regs["106-131"]["131"][17:19] == [42, 42]
    return regs["106-215"]["215"][8]


def gains(word, z):
    assert sum(x for x, _ in word[:28]) >= 14
    d = sum(x for x, _ in word[16:22])
    e = sum(x for x, _ in word[22:28])
    x, y = z[7], z[13]
    return (
        45 + d - e if y == 49 else 46 + (max(d, e) == 4) * (2 * (x == 47) - (y == 53))
    )


def main():
    training = [{}, {}]
    profiles = {}
    rows = {}
    prior = {}
    relays = {}
    inputs75 = {}
    checks = Counter()
    for paired in (False, True):
        masks = Counter()
        failures = [set(), set()]
        seen = Counter()
        for name, w, r, regs in books(paired):
            key = ("d" if paired else "") + name
            mask = Z["stops"](w, r)
            masks[mask] += 1
            if mask != "111":
                continue
            a, b = P["read"](w, r)[-1]
            assert [r["start"][i][0] for i in ("170", "131")] == [16, 23]
            word, z = prefix(w[170], a - 16), tuple(regs["170-75"]["170"][: a - 16])
            if any(key in pair for pair in PAIRS):
                profiles[key] = ancestry(w, r, regs)
            val = hearing(w, r, regs)
            paths = Z["PATHS"]["lengths"](w)
            assert paths[0] == paths[1] and sum(paths[0][:2]) == paths[0][2]
            span = gaps(w, r)
            zz = tuple(regs["170-139"]["170"][: len(z)])
            rows[key] = word, zz, span, val, paths
            if not paired:
                comparison = (
                    Z["local_reports"](w, r, regs["170-131"]),
                    regs["106-131"]["131"][: b - 23],
                )
                prior[key] = comparison, word, z
                if key in {"base", "33", "54", "75", "108"}:
                    relays[key] = relay(w, r, regs)
                assert inputs75.setdefault((word, z), span) == span
            checks[paired] += gains(word, z) != val
            for h, y in enumerate(((paths, val), span)):
                x = inputs(w, regs, h == 0)
                if not paired:
                    assert training[h].setdefault(x, y) == y
                elif x in training[h]:
                    seen[h] += 1
                    if training[h][x] != y:
                        failures[h].add(key)
        print("Paired", paired, masks, seen, failures, flush=True)
        assert sum(masks.values()) == 161 and masks["111"] == 148

    assert [len(t) for t in training] == [20, 27]
    assert seen == {0: 130, 1: 123}
    assert failures == [
        {"d104", "d106", "d141", "d178", "d223"},
        {"d141", "d221", "d73"},
    ]
    print("Gains misses", checks)
    assert checks[False] == 0 and checks[True] == 14
    assert profiles["d102"][75] == profiles["d137"][75]
    assert profiles["73"][73] == profiles["d73"][73]
    assert [rows[k][2][1] for k in ("d102", "d137", "73", "d73")] == [
        4760,
        4712,
        4466,
        4478,
    ]
    assert rows["dbase"] == rows["33"]
    assert Counter(len(v[1]) for v in rows.values()) == {18: 17, 19: 279}
    assert len(inputs75) == 40
    both, ref, reports = prior["base"]
    assert rows["base"][2:] == ((808, 4268), 46, ((4, 26, 30),) * 2)
    same = {k for k, (_, word, z) in prior.items() if word == ref and z == reports}
    assert len(same) == 93 and all(rows[k][2:] == rows["base"][2:] for k in same)
    assert sum(word == ref for _, word, _ in prior.values()) == 134
    assert (
        sum(
            word == ref and rows[k][2] != (808, 4268)
            for k, (_, word, _) in prior.items()
        )
        == 9
    )
    assert {
        k
        for k, (view, _, _) in prior.items()
        if view == both and rows[k][2] != (808, 4268)
    } == {"33", "54", "75"}
    assert all(
        rows[k][2:] == ((808, 4496), 46, ((4, 26, 30),) * 2) for k in ("33", "54", "75")
    )
    assert relays == {"base": 39, "33": 40, "54": 41, "75": 41, "108": 40}
    assert prior["108"][0] == prior["33"][0] and rows["108"][2] == (808, 4268)
    assert [prior[k][2][7] for k in ("108", "33")] == [47, 46]
    items = list(rows.values())
    assert (
        sum(
            a[0] == b[0] and ratio_diff(a[2], b[2])
            for i, a in enumerate(items)
            for b in items[:i]
        )
        == 17860
    )
    unique(rows, profiles)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
