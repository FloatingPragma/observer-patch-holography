"""Order the repeated time marks and test the reply under the late continuation."""
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIRST = run_path(str(HERE.parent / "read.py"))
DIGEST = "015812f89a91f524708716d8cf76b63b845abe63701a4ab86bdaa9f03d0a803f"
N = 2048
RIVAL = (10000, (0, 1, 3, 9994, 9995, 9997))


def match(panel, row):
    """Match the four directed contacts by ordinal through the last joint window."""
    seen = {}
    books = {int(k): bytes.fromhex(w) for k, w in row["words"].items()}
    assert row["cut"] == [11, 8, 17]
    for u, size in zip((7, 16, 18), row["cut"], strict=True):
        previous = bytes.fromhex(panel["pilot"]["words"][str(u)])
        assert previous[:size] == books[u][:size]
    assert books[7] == bytes([5, 1, 2, 4, 5])+bytes(range(6))*(N+1)
    assert books[16] == bytes([3, 2])+bytes([3, 4, 5, 0, 1, 2])*(N+1)
    assert books[18] == bytes([4, 5])+bytes([2, 0, 1, 3, 4, 5])*(N+2)+bytes([2, 0])
    for u, v in ((7, 16), (16, 7), (7, 18), (18, 7)):
        issue = panel["roster"][str(u)][0].index(v)
        receipt = 3+panel["roster"][str(v)][1].index(u)
        sends = [j for j, c in enumerate(books[u], 1) if c == issue]
        arrivals = [j for j, c in enumerate(books[v], 1) if c == receipt]
        for i, j in zip(sends, arrivals, strict=True):
            seen[u, i] = v, j
    assert seen[18, 4] == (7, 1) and seen[7, 8] == (18, 12)
    assert seen[7, 2] == (16, 1) and seen[16, 2] == (7, 4)
    for k in range(0, 6*N+1, 6):
        assert seen[7, 7+k] == (16, 3+k) and seen[16, 8+k] == (7, 10+k)
        assert seen[7, 8+k] == (18, 12+k) and seen[18, 16+k] == (7, 11+k)
    return len(seen)


def finite(T, phase):
    """Even allowing new rates, each of these shapes rules out the extra turn."""
    _, a, v, r, s, t = (F(q, T) for q in phase)
    epsilon = 1+v-t
    alpha = 1-s+a
    beta = 1-r+a
    assert epsilon > 0 and beta > 0
    assert epsilon+(1+F(1, N))*beta >= F(2, N)
    assert alpha >= F(1, N)
    # The equal-period alternative has a strict gap between all issues
    # and all receipts in each half of the occupied run.
    assert r-v > F(1, 2)
    return FIRST["bounds"](T, phase, N)


def check():
    earlier = decompress((HERE.parent / "books.json.gz").read_bytes())
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(earlier).hexdigest() == FIRST["DIGEST"] and sha256(raw).hexdigest() == DIGEST
    panels, rows = json.loads(earlier), json.loads(raw)
    assert set(rows) == {"3,3,0,0,0", "4,0,1,0,1"}
    for key, row in rows.items():
        FIRST["local"](panels[key], True)
        assert row["totals"] == [29381514, 29338125]
        assert row["totals"][0]-row["totals"][1] == 43389
        assert match(panels[key], row) == 4*(N+1)+5
    assert F(9980, 10000) < 1-F(1, N)
    intervals = [finite(t, p) for t, p in [*FIRST["GRIDS"], RIVAL]]
    assert intervals[1][1] < intervals[0][0]
    return len(rows), N+1, intervals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
