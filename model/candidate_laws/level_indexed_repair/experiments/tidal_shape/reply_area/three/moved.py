"""Use only the two readers' words from two drives to calibrate all six workers."""

from fractions import Fraction as F
from gzip import decompress
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
CLOCK = READ["CLOCK"]
CENTRES = READ["CENTRES"]


def rows(name):
    return json.loads(decompress((HERE / name).read_bytes()))


def books(row):
    """Pass the two journals, with their local names in neighbour order."""
    answer = {}
    for b, peers in CENTRES.items():
        payers = row["incoming"][b]
        slots = {v: 3 + payers.index(row["sites"][v]) for v in peers}
        answer[b] = CLOCK["observe"](bytes.fromhex(row["words"][b]), slots, peers)
    return answer


def passive(*readings):
    ratios = {}
    for book in readings:
        for b, peers in CENTRES.items():
            turns, counts, _ = book[b]
            assert sum(counts) == 3 * turns
            assert sum(n > turns for n in counts) == 1
            for v, n in zip(peers, counts, strict=True):
                if n <= turns:
                    r = F(n, turns)
                    assert F(1, 3) <= r < F(1, 2)
                    assert ratios.setdefault(v, r) == r
    return ratios


def predict(first, second):
    r = passive(first, second)
    assert set(r) == {0, 1, 2, 3, 6, 8}
    assert r[0] == 1 / (3 - r[1] - r[2])
    assert r[3] == 1 / (3 - r[6] - r[8])
    m = CLOCK["response"](r)
    assert r[1] == F(1, 3) and 3 - 1 / r[6] == F(1, 3)
    # For one tip input on each arm and closed hands, count inputs
    # from the responding tip at 1, or the two stations beyond Y.
    ty, (six, _, from_x), _ = first[3]
    tx, (one, _, from_y), _ = second[0]
    assert six > ty and one > tx
    n, k = 8 * six - 3 * ty, 3 * one - tx
    assert from_x % first[0][0] == 0 and from_y == second[3][0]
    assert from_x // first[0][0] * first[0][1][2] == ty
    assert second[3][1][2] == tx
    # Candidate phase displacement. Test sufficiency by exhaustive advance.
    assert n % k == 0 and gcd(six, n) == 1
    stride = pow(six, -1, n) * second[3][1][0] * (n // k) % n
    assert gcd(stride, n) == n // k
    return m, n, k, stride


def compare(w, a, b):
    p, q = books(a), books(b)
    m, n, k, stride = predict(p, q)
    assert set(m) == {(i, j) for i in passive(p, q) for j in passive(p, q)}
    assert (n, k, stride) == (12110, 865, 6958)
    assert q[0] == (161, (342, 69, 72), 2666)
    assert q[3] == (72, (27, 28, 161), 1178 if b["level"] == 2 else 1179)
    assert set(passive(p, p)) == {0, 1, 2, 8}
    assert set(passive(q, q)) == {2, 3, 6, 8}
    # Independent clearance, contact and purchase checks start here.
    for source in (a, b):
        assert source["sites"][:12] == w["sites"]
        assert source["first"][:12] == w["first"]
        ids = set(w["sites"])
        for i in range(12):
            assert [v if v in ids else w["sink"] for v in source["doors"][i]] == w[
                "doors"
            ][i]
    grids, paid = READ["work"](w)
    assert m == paid
    assert CLOCK["response"](passive(q, p)) == m
    for c, peers in CENTRES.items():
        assert READ["gram"]([passive(p, q)[i] for i in peers]) == grids[c]
    print("New periods", q, "inlet counts", n, k, "stride", stride)
    return n, k, stride


def settings():
    archive, moved = rows("books.json.gz"), rows("moved.json.gz")
    assert len(moved) == 4
    for level in (2, 202):
        for priority in (False, True):
            (w,) = [
                r
                for r in archive
                if r["level"] == level
                and r["priority"] == priority
                and r["kind"] == "work"
            ]
            (a,) = [
                r
                for r in archive
                if r["level"] == level
                and r["priority"] == priority
                and r["kind"] == "long"
            ]
            (b,) = [
                r for r in moved if r["level"] == level and r["priority"] == priority
            ]
            yield w, a, b


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for triple in settings():
        compare(*triple)
