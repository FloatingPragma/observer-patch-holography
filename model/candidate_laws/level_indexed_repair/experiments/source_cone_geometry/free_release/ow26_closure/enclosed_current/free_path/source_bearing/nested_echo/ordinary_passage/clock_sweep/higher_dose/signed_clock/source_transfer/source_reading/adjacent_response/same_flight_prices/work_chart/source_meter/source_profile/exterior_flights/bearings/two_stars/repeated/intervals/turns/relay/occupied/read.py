"""Replay the two-unit purchase and extend rival clocks to every recorded contact."""
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PILOT = run_path(str(HERE.parent / "read.py"))
BASE = PILOT["BASE"]
DIGEST = "25563255b5ced37b83a4bbed11d6e50cce08c4eddb22c3de5626a076f905f0bf"
N = 73


def clocks(books, sent):
    """Give times in a comparison chart, with every delivery strictly positive."""
    _, incoming, todo = BASE["project"](books, sent, (7, 16))

    def fit(period7, period16, receipt, reply, back, stretch=0, vary=False):
        times = {(16, 1): receipt}
        for j in range(N+1):
            times[7, 2+6*j] = period7*j + (stretch if j else 0)
        for j in range(87):
            times[16, 2+6*j] = period16*j + reply + stretch
        for j in range(N):
            times[7, 6+6*j] = period7*j + back + stretch
        if vary:
            for j in range(2, N, 2):
                times[7, 2+6*j] += 1
                times[16, 2+6*j] -= 1
        BASE["extend"](todo, times, sent, incoming, 0, True)
        a = [times[7, 2+6*j] for j in range(N+1)]
        b = [times[16, 2+6*j] for j in range(N+1)]
        p, q = a[1]-a[0], b[1]-b[0]
        w = F(b[0]-receipt, q)
        z = F(times[7, 6]-a[0], p)
        span = F(a[N]-a[0], p)
        growth = F(b[N]-b[0], q) / span
        assert 0 < z < 1 and 0 < w < z*growth/(1-z/span)
        assert growth == (F(2*N, N+1) if stretch else 1)
        if not stretch and not vary:
            assert F(q, p) > 1-z/N
        # Strict order of all pins used in the sharpness argument.
        if not (stretch or vary):
            assert a[0] < receipt < b[0] and a[N] < b[N]
            for j in range(N):
                assert a[j] < b[j] < times[7, 6+6*j] < a[j+1]
        return w

    # Even equal periods and equal returns leave the split of travel and handling open.
    assert fit(12, 12, 2, 6, 8) == F(1, 3)
    assert fit(12, 12, 4, 6, 8) == F(1, 6)
    assert fit(12, 12, 2, 6, 8, vary=True) == F(1, 3)
    assert fit(12, 12, 2, 6, 8, stretch=12) == F(4, 3)
    assert fit(10000, 9980, 1, 9985, 9990) == F(9984, 9980) > 1
    # z = 73/74. The sharp supremum of w here is one.
    assert fit(740000, 730001, 1, 729999, 730000) == F(729998, 730001) < 1


def compare(books, sent):
    assert sent[7, 4] == (0, 1) and sent[0, 2] == (7, 5)
    assert books[7][:1] == bytes([5]) and books[16][:2] == bytes([3, 2])
    assert books[16][2:2+86*6] == bytes([3, 4, 5, 0, 1, 2])*86
    for j in range(N):
        k = 6*j
        assert books[7][1+k:8+k] == bytes([1, 2, 0, 3, 4, 5, 1])
        assert sent[7, 2+k] == (16, 1 if j == 0 else k-3)
        assert sent[16, 2+k] == (7, 6+k)
    assert sent[7, 2+6*N] == (16, 6*N-3)
    assert sent[16, 2+6*N] == (7, 443)
    assert books[7][1+6*N:7+6*N] != bytes([1, 2, 0, 3, 4, 5])
    clocks(books, sent)


def load(path, expected):
    raw = decompress((path / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def check():
    old = load(HERE.parent, PILOT["DIGEST"])
    data = load(HERE, DIGEST)
    assert set(data) == set(old) == {"3,3,0,0,0", "4,0,1,0,1", "4,1,1,0,0"}
    totals = []
    for label, panel in sorted(data.items()):
        short = label != "4,1,1,0,0"
        earlier = old[label]
        PILOT["local"](earlier, short)
        assert panel["sink"] == earlier["sink"]
        for key in ("opening", "roster"):
            assert panel[key].keys() - earlier[key].keys() == {"710"}
            assert all(panel[key][u] == x for u, x in earlier[key].items())
        for key in ("receipt", "reply", "marks_from_7"):
            assert panel["pilot"][key] == earlier["free"][key]
        books, sent = PILOT["replay"](panel, "pilot", amount=2)
        totals.append(len(sent))
        if short:
            assert bytes.fromhex(earlier["pilot"]["words"]["7"])[:5] == bytes([5, 1, 2, 4, 5])
            compare(books, sent)
        else:
            assert books[7][:5] == bytes([5, 1, 2, 0, 5])
            assert books[16][:2] == bytes([3, 0])
            assert sent[7, 2] == (16, 1) and sent[16, 2] == (29, 1)
    assert totals == [36954, 36954, 36904]
    return sum(totals), N


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
