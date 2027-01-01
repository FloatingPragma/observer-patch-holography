"""Compare two marked returns with the slow branch on the same six releases."""
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
OPEN = run_path(str(EXPERIMENTS / (
    "source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/"
    "source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/"
    "source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/"
    "source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/"
    "intervals/turns/opening/read.py"
)))
MODEL = run_path(str(HERE.parent / "equal_flights.py"))
BASE = MODEL["BASE"]


def trial(i, lab, arm, grids):
    p, h, _, slow, x, f, y = lab["sites"]
    assert p == (662994, 1728332)[i]
    _, books, sent, incoming, _, marks = MODEL["trial"](lab, arm)
    latest, _, todo = BASE["project"](books, sent, (p, h, x, y))
    direct, turns, _, _ = BASE["turns"](books, latest, incoming, (p, h), 88)
    leaves = []
    for (u, j), q in marks.items():
        if u != y:
            continue
        v, m = sent[y, j+1]
        assert v == f and books[y][j-1:j+1] == bytes((3, 2-2*i))
        assert books[f][m-1:m+3] == bytes((3, 4, 5, 2))
        start, stop = incoming[f, m+1+i], sent[f, m+3]
        assert start[0] == stop[0] == p and turns[start] == turns[stop] == q-2
        assert books[p][start[1]-1] == 0 and books[p][stop[1]-1] == 5-2*i
        leaves.append((q, j, m))
    assert len(leaves) == 16 and len(marks) == 24
    if arm == "free" and i == 0:
        MODEL["comparison"](lab["sites"], books, sent)
        assert (30, 41, 125) in leaves
        assert sent[p, 144] == (f, 126) and sent[f, 128] == (p, 148)
        assert sent[p, 141] == (slow, 61) and sent[slow, 62] == (p, 142)
        assert books[slow][60:62] == bytes((4, 0))
        assert books[p][140:142] == bytes((2, 3))
    if arm == "free" and i == 1:
        assert (27, 37, 113) in leaves
        assert sent[p, 128] == (f, 115) and sent[f, 116] == (p, 131)

    scale = len(todo)+1  # equal_flights.exact subdivides every half slot by this factor
    results = []
    for T, phase, d, _ in grids:
        _, a, v, r, s, t = phase
        b, c, k, wrap = v-a, r-v, s-r, T-t
        assert b == t-s and b > a and 2*c > T and c-2*d == wrap-k
        offset = phase[1+i]+d-s
        anchors = {(u, j): n*T + phase[books[u][j-1]] + offset*int(u == h)
                   for (u, j), n in turns.items()}
        assert all(anchors[stop]-anchors[start] == d for start, stop in direct)
        anchors.update({leaf: (q-3)*T+s for leaf, q in marks.items()})

        def attempt(gap=None, change=0):
            # F's 452 duration is t-2d at A. Vary only B's transfer by change.
            pins = anchors.copy()
            if gap is not None:
                for _, _, m in leaves:
                    stop = anchors[sent[f, m+3]]-d
                    pins[f, m+1] = stop - (t-2*d+i*change)
                    pins[f, m] = pins[f, m+1]-gap
            dates = MODEL["exact"](todo, pins, sent, incoming, d, True)
            if not dates:
                return False

            def span(u, j, end):
                return dates[u, end]-dates[u, j]

            if not i and arm == "free":
                assert span(slow, 61, 62) == (wrap-k)*scale
            for _, j, m in leaves:
                wait = span(y, j, j+1)
                full = span(f, m, m+3)
                suffix = span(f, m+1, m+3)
                if i:
                    assert wait+full == (t-2*d+wrap-k)*scale
                else:
                    assert suffix == (t-2*d)*scale
                    assert wait+full-suffix == (b+wrap)*scale
                if gap is not None:
                    assert suffix == (t-2*d+i*change)*scale
                    assert full-suffix == gap*scale
                    expected = wrap-k-change if i else b+wrap
                    assert wait == (expected-gap)*scale > 0
            return True

        assert attempt()
        result = attempt(k)
        assert result == (not i or wrap > 2*k)
        if T == 34:
            assert k == 2 and wrap == 4
            assert attempt(k//2)
            if i:
                assert attempt(k, -1)
        results.append(result)
    return len(sent), len(leaves), results


def check():
    assert OPEN["opening"]() == (620, 162)
    grids = [g for g in OPEN["GRIDS"] if 2*(g[1][3]-g[1][2]) > g[0]]
    assert [g[:3] for g in grids] == [
        (34, (0, 2, 6, 24, 26, 30), 8),
        (38, (0, 2, 6, 26, 28, 32), 8),
    ]
    data = decompress((BASE["LAB"] / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == BASE["SOURCE"]["DIGEST"]
    rows = [trial(i, lab, arm, grids) for i, lab in enumerate(json.loads(data))
            for arm in ("free", "F", "Y")]
    counts, marks, fits = zip(*rows)
    return sum(counts), sum(marks), tuple(map(sum, zip(*fits)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
