"""Check a one-unit shift with unchanged final outgoing counts. See STORED_ORDER.md."""

from collections import Counter
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_stored_order.py"))
B = run_path(str(HERE / "pilot_report.py"))
U, P = A["U"], A["P"]
DIGEST = "2e3b0bbb47b863cd19a300de4f29f3ad8f7adb2b99026d0991d1a25180445280"
WALK = [
    4230,
    4027,
    4228,
    4025,
    3826,
    4025,
    4224,
    4433,
    4646,
    4865,
    5084,
    4861,
    5084,
    5313,
    5544,
    5311,
    5544,
    5783,
    6026,
    5785,
    6028,
    6277,
    6452,
]


def margin(links, blank, w):
    # Compare ordered outgoing doors even where the two local intakes differ.
    extra = {}
    for u in blank.keys() | w.keys():
        a = [k % 8 for k in blank.get(u, b"") if k % 8 < 3]
        b = [k % 8 for k in w.get(u, b"") if k % 8 < 3]
        assert a == b[: len(a)]
        if len(a) != len(b):
            extra[u] = [links[u][j] for j in b[len(a) :]]
    assert len(extra) == 19 and 3251 not in extra
    for u, v in pairwise(WALK):
        assert extra[u].pop(0) == v
    assert all(not row for row in extra.values())
    return extra.keys()


def compare(graph, sources, reference, row):
    h, c, when, cuts, (posts, pages, holder) = row
    w = B["unpack"](posts)
    assert len(w) == len(posts)
    blank, report = reference[None, c]
    assert [cut[:2] for cut in cuts if cut[0] != U] == report
    assert all(n == 3 for u, k, n in cuts if u != U)
    job = [(i, n) for u, i, n in cuts if u == U]
    if type(when) is int:
        positions = [i for i, k in enumerate(w[U], 1) if (k % 8 >= 3) == (when > 0)]
        assert job == [(positions[abs(when) - 1], 1)]
    elif when == "clear":
        assert job == [(len(blank[U]), 1)]
    else:
        assert not job and w == reference[h, c][0]
    if when == "clear":
        # Blank followed by a separate clearance. Check every additional posting.
        assert all(w[u].startswith(b) for u, b in blank.items())
        suffix = {
            u: b[len(blank.get(u, b"")) :]
            for u, b in w.items()
            if b != blank.get(u, b"")
        }
        assert suffix.keys() == set(WALK[:-1])
        streams = {u: iter(b) for u, b in suffix.items()}
        for u, v in pairwise(WALK):
            k = next(streams[u])
            assert k % 8 < 3 and graph[0][u][k % 8] == v and k >> 3 == 29
            if v in streams:
                assert next(streams[v]) == 8 * 29 + 3 + graph[1][v].index(u)
        assert all(next(it, None) is None for it in streams.values())
    else:
        B["replay"](graph, sources[h][0], w, {B["K"]: 216, 2893: 1}, cuts)
    assert B["date"](w[P], graph[2], 1) == {18: 19, 19: 24, 20: 55}[c]
    assert w[P] == blank[P]
    if when != "blank":
        changed = margin(graph[0], blank, w)
        if when == "clear":
            assert changed == {u for u in w if w[u] != blank.get(u, b"")}
    if when == 1:
        assert w == reference[U, c][0]
    assert (
        len(pages[0]) == len(holder[0]) == 64 and len(pages[1]) == len(holder[1]) == 10
    )
    return w, pages, holder


def pair(graph, w):
    b = w[3251]
    assert len(b) == 99 and sum(k % 8 >= 3 for k in b) == 48
    result = []
    c = 17
    for a, d in pairwise(b):
        c += int(a % 8 >= 3)
        if c > 60 and a % 8 >= 3 and d % 8 >= 3:
            assert {graph[1][3251][k % 8 - 3] for k in (a, d)} == {3072, 3434}
            result.append(c)
    return result


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "STORED_ORDER_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    raw = B["data"](A["FILE"], DIGEST)
    pilots = B["data"](B["A"]["FILE"], B["DIGEST"])
    for (rev, graph, sources, _), (flag, rows), (f, older) in zip(
        B["preparations"](), raw, pilots, strict=True
    ):
        assert rev == f == flag
        ref = {
            (h, c): (B["unpack"](b), g)
            for h, n, x, c, late, g, b in older
            if h in (None, U) and n == 216 and not late and x == 3251
        }
        assert [row[:3] for row in rows] == [
            [h, *s] for h in (None, U) for s in A["settings"](h)
        ]
        data = {(row[1], row[2]): compare(graph, sources, ref, row) for row in rows}
        for c in (18, 19, 20):
            arm = {t: v for (k, t), v in data.items() if c == k}
            assert len(arm) == 10
            assert all(v[1] == arm["blank"][1] for v in arm.values())
            assert arm[-3][2] == arm["clear"][2]
            assert arm[-3][0][U] == arm["clear"][0][U]
            assert arm[-3][0][3251][:89] == arm["clear"][0][3251][:89]
            outcomes = Counter()
            for t, (w, _, _) in arm.items():
                expected = [64]
                if t in ("blank", "clear"):
                    expected = [61]
                elif t == -3 or (c == 18 and t in (3, 4, -2)):
                    expected = []
                assert pair(graph, w) == expected
                outcomes.update([tuple(expected)])
            print("reverse", rev, "report", c, outcomes)


if __name__ == "__main__":
    check()
