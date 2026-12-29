"""Score independently bought face readings and bilateral E/J histories on one clock."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path
from math import prod

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
FIELD = run_path(str(PI / "photon/field_release/read.py"))
load = FIELD["load"]
SPHERE = run_path(str(PI / "levels.py"))
WATCH = 32670725


def det(rows):
    return sum(
        (-1) ** sum(j > k for i, j in enumerate(p) for k in p[i + 1 :])
        * prod(row[col] for row, col in zip(rows, p, strict=True))
        for p in permutations(range(4))
    )


def main():
    d = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    q0, _ = run_path(str(PI / "charge/read.py"))["calibrate"](
        load(PI / "charge/books.json.gz")
    )
    q = {u: (v + 1) % 3 - 1 for u, v in q0.items()}
    r = {int(u): v for u, v in d["chart"].items()}
    faces = d["faces"]
    ring = faces[0]
    assert ring == prior["names"][:6] and len(d["rim"]) == 24 and len(faces) == 7
    motor = prior["names"][12]
    clock = prior["names"][6]
    for u, (doors, priority) in r.items():
        assert [SPHERE["door"](202, u, k)[0] for k in range(3)] == doors
        assert set(priority) == {v for v in doors if not SPHERE["drains"](202, v)}
    for i, (x, y) in enumerate(zip(ring, ring[1:] + ring[:1])):
        assert faces[i + 1][:2] == [y, x] and set(faces[i + 1]) & set(ring) == {x, y}

    def value(index):
        reports = dict(zip(d["rim"], d["reports"][index], strict=True))
        for u, (k, receipt) in reports.items():
            assert 0 <= k < 3
            v = r[u][0][k]
            if receipt is None:
                assert SPHERE["drains"](202, v)
            else:
                assert 3 <= receipt < 6 and r[v][1][receipt - 3] == u
        result = []
        for f in faces:
            b = 0
            for i, u in enumerate(f):
                sides = r[u][0]
                left = sides.index(f[i - 1])
                right = sides.index(f[(i + 1) % 6])
                assert (right - left) % 3 == 1
                k = reports[u][0]
                b += int(left < k) - int(right < k)
            result.append(b)
        return result

    def tickets(words):
        pay, got = Counter(), Counter()
        for s, t in words.items():
            u = int(s)
            for k in bytes.fromhex(t):
                if k < 3:
                    pay[u, r[u][0][k]] += 1
                else:
                    assert k < 6
                    got[r[u][1][k - 3], u] += 1
        assert got == Counter(
            {e: n for e, n in pay.items() if not SPHERE["drains"](202, e[1])}
        )
        return pay

    def checked_change(current, start, paid):
        delta = [b - a for a, b in zip(start, current, strict=True)]
        assert delta == [-FIELD["circulation"](f, paid) for f in faces]
        return delta

    B = [[0] * 7 for _ in range(15)]
    E = [[0] * 6 for _ in range(15)]
    J = [[0] * 6 for _ in range(15)]
    late = {
        tag: [[0] * 7 for _ in range(4)] for tag in ("actual", "same", "dark", "common")
    }
    operations = {tag: [0] * 3 for tag in late}
    generated = {}
    for sg, arm, archive in zip((1, -1), d["arms"], prior["ensemble"], strict=True):
        for row, old in zip(arm, archive, strict=True):
            assert row["opening"] == old["opening"]
            full = Counter()
            words = {}
            src = row["cuts"]
            assert len(src) == 15
            start = value(src[0]["faces"])
            for n, cut in enumerate(src):
                for u, t in cut["tickets"].items():
                    words[u] = words.get(u, "") + t
                paid = tickets(cut["tickets"])
                if not n:
                    continue
                assert paid[motor, clock] == (1 if n < 14 else 2)
                full.update(paid)
                delta = checked_change(value(cut["faces"]), start, full)
                for i, z in enumerate(delta):
                    B[n][i] += sg * z
                for i, (u, v) in enumerate(zip(ring, ring[1:] + ring[:1])):
                    E[n][i] += sg * (paid[u, v] - paid[v, u])
                    J[n][i] += sg * (
                        q.get(v, 0) * paid[u, v] - q.get(u, 0) * paid[v, u]
                    )
                    if n == 6 and i == 4:
                        assert paid[u, v] == paid[v, u] == 0
            oldwords = {str(prior["names"][i]): w for i, w in old["closing"]}
            assert (
                words == oldwords
                and row["reopened"]["actual"] == row["reopened"]["same"]
            )
            assert tickets(row["dark_history"]) == Counter(
                {(motor, v): 16 for v in r[motor][0]}
            )
            srcsink = [v for a, v in tickets(words) if a in ring and v not in ring]
            (outlet,) = srcsink
            common = row["reopened"]["common"]
            assert generated.setdefault(outlet, common) == common
            for tag, cuts in row["reopened"].items():
                first = value(cuts[0]["faces"])
                paid = Counter()
                if tag == "actual":
                    assert first == value(src[-1]["faces"])
                for i, cut in enumerate(cuts[1:], 1):
                    segment = tickets(cut["tickets"])
                    if i <= 2:
                        assert sum(v == WATCH for u, v in segment.elements()) == 1
                    paid.update(segment)
                    operations[tag][i - 1] += segment.total()
                    delta = checked_change(value(cut["faces"]), first, paid)
                    for j, x in enumerate(delta):
                        late[tag][i][j] += sg * x
    assert B[10] == [-4, 2, 1, 0, 0, 0, 1] and B[11] == [-3, 0, 2, 1, 0, 0, 0]
    assert B[12] == B[13] == B[14] == [0] * 7
    assert [sum(row[i] for row in E) for i in range(6)] == [0] * 6
    assert [sum(row[i] for row in J) for i in range(6)] == [1] * 6
    curl_sums = [sum(B[n][0] - B[n][i + 1] for n in range(1, 14)) for i in range(6)]
    assert curl_sums == [-17, -17, -15, -15, -17, -17]

    def coefficients(i, n):
        return [E[n + 1][i] - E[n][i], B[n][0], -B[n][i + 1], -J[n][i]]

    assert coefficients(4, 6) == [1, -1, 0, 0]
    minors = {
        i: det([coefficients(i, n) for n in ns])
        for i, ns in (
            (0, (6, 8, 9, 10)),
            (1, (6, 9, 10, 12)),
            (4, (6, 7, 9, 10)),
            (5, (5, 6, 7, 8)),
        )
    }
    assert minors == {0: 1, 1: 1, 4: 2, 5: -1}
    assert (
        late["actual"]
        == late["same"]
        == [[0] * 7, [0] * 7, [-4, 0, 0, 0, 0, 2, 2], [-9, 4, 0, 1, -2, 3, 2]]
    )
    assert late["common"] == [[0] * 7 for _ in range(4)]
    assert late["dark"][2:] == [[0, -2, -1, 0, 0, 1, 2], [1, 5, -1, 0, 2, -2, -5]]
    assert operations["actual"] == [74, 140, 4053]
    print("Seven-face curl integrals", curl_sums, "four exact minors", minors)
    print(
        "Face changes at exterior receiver's second new credit",
        late["actual"][2],
        "; at clearance",
        late["actual"][3],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
