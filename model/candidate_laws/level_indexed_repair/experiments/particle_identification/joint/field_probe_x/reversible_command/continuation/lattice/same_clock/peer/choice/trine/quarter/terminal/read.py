"""Read the whole book at the last outlet. Optionally run the one-gate control."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent.parent
R = run_path(str(HERE / "read.py"))
Q, D = R["Q"], R["D"]
Z, L, R_AXIS, M, N = 0, 1, 2, 4, 7
AXES = Z, L, R_AXIS, M, N


def exchange(v):
    """Keep the first two splits. Toggle the last iff the first two differ."""
    a, b, c = Q["bits"](v)
    return a + 2 * b + 4 * (a ^ b ^ c)


def native(lab, outside):
    """Write once. Fork before a choice at C alone. Compare every exterior byte."""
    import numpy as np

    driver = run_path(str(HERE / "acquire.py"))
    width, sense = lab["mount"]
    opening, ids, cells, chart, parent, root = driver["L"]["layout"](width, sense)
    assert cells == lab["cells"] and root == lab["root"]
    assert json.loads(json.dumps((chart, parent))) == [lab["chart"], lab["parent"]]
    quiet = driver["A"]["Settlement"](opening).advance()
    assert quiet.settled and not quiet.credit.any()
    rig = driver["LAB"]
    tickets = set(Q["enroll"](M)) | set(Q["enroll"](M, True))
    count = 0
    for v, t in sorted(tickets):
        config = [
            (x, x ^ y, x ^ z)
            for x, y, z in zip(
                Q["bits"](t), Q["bits"](v), Q["bits"](exchange(v)), strict=True
            )
        ]
        written = rig["DRV"]["fork"](quiet)
        app = rig["Lab"](written, ids)
        for cell in cells:
            for k in D["SUPPLY"]:
                app.funds(cell[k], 1)
        for cell, cfg in zip(cells, config, strict=True):
            app.command([ids[cell[k]] for k in D["schedule"](cfg, 0)[0]])
        assert written.debit.sum() == written.credit.sum() == 18
        for switch in (0, 1):
            b = rig["DRV"]["fork"](written)
            app = rig["Lab"](b, ids)
            for i, (cell, cfg) in enumerate(zip(cells, config, strict=True)):
                order = switch if i == 2 else 0
                app.command([ids[cell[k]] for k in D["schedule"](cfg, order)[1]])
            for cell in cells:
                for k in D["RETIRE"]:
                    app.park(cell[k])
            assert b.credit.sum() == b.debit.sum() == 33
            assert not b.page.any() and b.stock[:-1].max() == 1
            assert all(
                b.credit[ids[int(k)]] == b.debit[ids[int(k)]] == 0 for k in outside
            )
            split = exchange(v) if switch else v
            for s in range(8):
                shot = driver["release"](b, ids, cells, Q["bits"](s), sense)
                active = set(np.flatnonzero(shot.credit + shot.debit))
                assert active <= {ids[int(k)] for k in chart}
                expected = lab["records"][f"{split}{t}0{s}"]
                assert all(
                    shot.words(ids[int(k)]).tobytes().hex() == expected[k]
                    for k in outside
                )
                count += 1
    assert count == 640
    return count


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    return json.loads(raw)


def exterior(lab):
    private = {str(c[k]) for c in lab["cells"] for k in D["template"]()}
    assert len(private) == 39
    return sorted(set(lab["chart"]) - private)


def observe(word):
    """One incoming byte in the terminal's complete book. No setting input."""
    (receipt,) = word
    assert 3 <= receipt % 8 <= 5
    return receipt // 8


def audit(lab, outside):
    R["audit"](lab)
    chart = {int(k): doors for k, doors in lab["chart"].items()}
    root = lab["root"]
    relay = chart[root][0][1]
    end = chart[relay][0][(chart[relay][0].index(root) + 1) % 3]
    assert {str(root), str(relay), str(end)} <= set(outside)
    local = {}
    joint = {}
    for key, books in lab["records"].items():
        local[key] = tuple(bytes.fromhex(books[str(k)]) for k in (root, relay, end))
        joint[key] = tuple(books[k] for k in outside)
        w, r, e = local[key]
        assert len(r) == 4 and r[2] // 8 == r[3] // 8 == observe(e)
        assert observe(e) == w[4] // 8 == (w[0] // 8 | w[1] // 8 | w[3] // 8)
        if int(key[-1]) not in (Z, N):
            assert observe(e) == 7

    def rows(axis, s, minus=False, flip=0):
        return [f"{v}{t}{flip}{s}" for v, t in Q["enroll"](axis, minus)]

    for s in range(8):
        # Keep the joint exterior record at each setting, including all prefixes.
        common = None
        for axis in AXES:
            balanced = Counter()
            for minus in (False, True):
                keys = rows(axis, s, minus)
                balanced.update(joint[k] for k in keys)
                if s in (Z, N):
                    hit = 3 if s == Z else 5
                    count = sum(observe(local[k][2]) == hit for k in keys)
                    assert 4 * count == sum(
                        R["observe"](local[k][0]) == 1 for k in keys
                    )
            common = balanced if common is None else common
            assert common == balanced

        turned = rows(L, s, flip=1)
        mix = rows(L, s) + rows(R_AXIS, s)
        assert Counter(joint[k] for k in turned) == Counter(
            joint[k] for k in rows(M, s)
        )
        for books, differs, delta in (
            (joint, (M, N), 24),
            ({k: v[1:] for k, v in local.items()}, (N,), 6),
            ({k: v[2] for k, v in local.items()}, (N,), 6),
        ):
            a = Counter(books[k] for k in turned * 2)
            b = Counter(books[k] for k in mix)
            assert (a - b).total() == (delta if s in differs else 0)
        if s == Z:
            assert all(
                joint[k] == joint[j] for k, j in zip(rows(L, s), turned, strict=True)
            )

    for minus in (False, True):
        tickets = tuple(Q["enroll"](M, minus))
        assert Counter((exchange(v), t) for v, t in tickets) == Counter(
            Q["enroll"](N, minus)
        )
        for s in range(8):
            m, n = (Counter(joint[k] for k in rows(axis, s, minus)) for axis in (M, N))
            assert (m - n).total() == (24 if s in (M, N) else 0)
        for v, t in tickets:
            for s in range(8):
                a, b = (f"{z}{t}0{s}" for z in (v, exchange(v)))
                (w, r, e), (x, y, f) = local[a], local[b]
                assert w[:3] == x[:3] and r[:2] == y[:2]
                if s < M:
                    assert joint[a] == joint[b]
                if s != N:
                    assert (r, e) == (y, f)
                else:
                    assert (r == y) == (e == f)

    counts = []
    for axis, minus in product((L, R_AXIS, M, N), (False, True)):
        runs = [local[k] for k in rows(axis, N, minus)]
        for i, j in combinations((0, 1, 3), 2):
            pairs = Counter((w[i], w[j]) for w, _, _ in runs)
            assert len(pairs) == 4 and set(pairs.values()) == {8}
        counts.append(sum(observe(e) == 5 for _, _, e in runs))
    assert counts == [5, 3, 5, 3, 2, 6, 8, 0]

    # On each M+ ticket use both choices of the last split with equal weight.
    # This discards only the correlation of the third selected sign at N.
    control = Counter()
    hits = 0
    for v, t in Q["enroll"](M):
        for s in range(8):
            a, b = (f"{z}{t}0{s}" for z in (v, v ^ 4))
            if s < M:
                assert joint[a] == joint[b]
            if s != N:
                assert local[a][1:] == local[b][1:]
            else:
                for key in (a, b):
                    w = local[key][0]
                    control[w[0], w[1], w[3]] += 1
                    hits += observe(local[key][2]) == 5
    assert len(control) == 8 and set(control.values()) == {8}
    assert hits == 8
    if root == 32674306:
        assert [[w.hex() for w in local[k]] for k in ("5107", "1107")] == [
            ["2b2c283d39", "2b283c39", "3b"],
            ["2b2c282d29", "2b282c29", "2b"],
        ]
    return root, relay, end, tuple(counts[::2])


def check(run_native=False):
    labs = archive()
    assert [lab["mount"] for lab in labs] == [[4, 1], [5, 1], [6, -1]]
    answer = []
    for lab in labs:
        outside = exterior(lab)
        result = audit(lab, outside)
        if run_native:
            assert native(lab, outside) == 640
        answer.append(result)
    return tuple(answer)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. Use --native to repeat the one-gate control."
        )
    print(check(bool(sys.argv[1:])))
