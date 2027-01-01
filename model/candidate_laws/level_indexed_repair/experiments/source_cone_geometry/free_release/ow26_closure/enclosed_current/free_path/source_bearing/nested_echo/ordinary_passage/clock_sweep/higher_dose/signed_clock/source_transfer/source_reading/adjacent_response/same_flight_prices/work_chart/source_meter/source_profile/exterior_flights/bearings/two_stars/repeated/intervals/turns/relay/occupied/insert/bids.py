"""Invert the intervention at 7, verify the two journals and bound their relative rates."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
DIGEST = "0ab1fc93349dffa821b86f8b0cbc5cff3476407762f98fde841a5145b19bd7b4"
K = [4, 6, 8, 9, 10, 11, 12, 14, 15, 16, 17, 18, 20, 21, 22, 23,
     24, 25, 26, 27, 28, 29, 30, 32, 33, 34, 35, 36, 37]
COUNTS = [5, 10, 13, 16, 16, 20, 22, 26, 29, 31, 32, 35, 40, 43, 46, 47,
          51, 54, 55, 57, 62, 62, 66, 71, 74, 77, 80, 81, 85]
PREDICTED = dict(zip(K, COUNTS, strict=True))


def decode(answers):
    """Input only the grant setting and the paired marks delivered directly to 7."""
    lengths = []
    for k in range(39):
        e, l = answers[k]
        delta = [a-b for a, b in zip(e, l, strict=True)]
        n = sum(delta)
        assert 0 < n < len(delta) and delta == [1]*n+[0]*(len(delta)-n)
        lengths.append(n)
    costs = [next(k for k, n in enumerate(lengths) if n > i) for i in range(1, 88)]
    start = [3*j+costs[0]-v for j, v in enumerate(costs[:-1])]
    close = [3*j+costs[1]-v for j, v in enumerate(costs[1:])]
    return lengths, costs, start, close


def brackets(panel, m, close, costs):
    """Verify actual receipts at both ends of every claimed enclosure."""
    assert panel["roster"]["16"][0][1] == panel["roster"]["16"][1][2] == 33
    assert panel["roster"]["33"][0][1] == panel["roster"]["33"][1][0] == 16

    def positions(word, code):
        return [i for i, x in enumerate(word, 1) if x == code]

    for arm, row in panel["arms"].items():
        x, y = (bytes.fromhex(row["words"][k]) for k in ("16", "33"))
        send, recv = positions(x, 1), positions(y, 3)
        back = dict(zip(positions(y, 1), positions(x, 5), strict=True))
        assert len(send) == len(recv)
        offset = int(arm == "late")
        first = 7-offset
        closes = []
        for j in range(86):
            u, v, end = first+6*j, recv[j], first+6*(j+1)
            assert x[u-1:end] == bytes([5, 1, 2, 0, 3, 4, 5])
            assert send[j] == u+1
            first_pay = v+next(i for i, z in enumerate(y[v:], 1) if z < 3)
            closes.append(first_pay-1)
            assert back[v+y[v:].index(1)+1] == end
            assert sum(z >= 3 for z in y[closes[0]:closes[j]]) == close[j]
            assert sum(z < 3 for z in y[closes[0]:closes[j]]) == 3*j
            assert sum(code >= 3 for code in y[first:v]) == m[j]
            if j < 85:
                issues = [code for code in y[v:recv[j+1]] if code < 3]
                assert issues == ([1, 2, 0] if offset else [2, 0, 1])
            if not offset:
                # Receipts available before the final issue triple preceding this mark.
                paid = 3*(j+1)
                arrived = sum(code >= 3 for code in y[2:v-1])
                assert costs[j] == paid-arrived
        assert closes[0] == 9-offset and closes[-1] == 483-offset
        assert y[closes[0]-1] == y[closes[-1]-1] == 5
        assert close[-1] == 219 and closes[-1]-closes[0]-219 == 255
        assert recv[0] == first and recv[85] == 481-offset
        assert y[first-1:first+6] == (bytes([3, 4, 5, 1, 2, 0, 3]) if offset
                                      else bytes([3, 4, 5, 2, 0, 1, 3]))
        # Same Early book, another issue order inside two complete turns at 16.
        if not offset:
            assert y[640:647] == bytes([3, 4, 5, 0, 1, 2, 3])
            assert send[recv.index(641)] == 683 and back[650] == 694
            assert x[681:694] == bytes([5, 1, 2, 0, 3, 4]*2+[5])


def rates(m, closing):
    spans = [(i, j, 3*(j-i), m[j]-m[i]) for j in range(1, len(m)) for i in range(j)]

    def bounds(eps):
        d = 2*eps
        lo = max(((n-3-d)/(s+d), i, j) for i, j, n, s in spans)
        hi = min(((n+3+d)/(s-d), i, j) for i, j, n, s in spans if s > d)
        return lo, hi

    if closing:
        threshold, r = F(61, 316), F(85, 73)
        assert bounds(F(0)) == ((F(13, 11), 0, 14), (F(168, 145), 30, 85))
        assert bounds(threshold) == ((r, 0, 30), (r, 30, 85))
        assert bounds(F(1, 2)) == ((F(176, 153), 0, 60), (F(217, 185), 14, 85))
        assert r == F(3*85, m[-1])
    else:
        threshold, r = F(153, 914), F(246, 211)
        assert bounds(F(0)) == ((F(13, 11), 1, 15), (F(159, 137), 31, 83))
        assert bounds(threshold) == ((r, 1, 31), (r, 31, 83))
        assert bounds(F(1, 2)) == ((F(176, 153), 1, 61), (F(208, 177), 15, 83))
    assert max(abs(n-s)-3 for _, _, n, s in spans) == 33
    # Construct strictly ordered reading dates just inside the infimum.
    eps = threshold+F(1, 100000)
    residual = [3*j-r*v for j, v in enumerate(m)]
    origin = (max(residual)+min(residual)+3)/2
    last = -1
    for j in range(87):
        windows = [(3*j, eps)]
        if j < 86:
            windows.append((origin+r*m[j], r*eps))
        for t, slack in windows:
            last = max(last+F(1, 1000000), t-slack)
            assert last <= t+slack


def check():
    panels = R["load"]("books.json.gz", R["DIGEST"])
    old = R["load"]("sweep.json.gz", R["SWEEP"])
    new = R["load"]("bids.json.gz", DIGEST)
    assert set(old) == set(new) and len(new) == 2
    paid = replies = 0
    for source in new:
        assert set(map(int, new[source])) == set(K)
        answers = {int(k): (a["early"]["direct"], a["late"]["direct"])
                   for k, a in (old[source] | new[source]).items()}
        lengths, costs, m, close = decode(answers)
        assert (costs[0], costs[-1], m[0], m[-1]) == (2, 38, 0, 219)
        assert all(lengths[k] == n for k, n in PREDICTED.items())
        brackets(panels[source], m, close, costs)
        assert close != m and m[-1] == close[-1]
        rates(m, False)
        rates(close, True)
        for k in K:
            paid += R["compare"](panels[source], new[source], k, PREDICTED)
            replies += len(answers[k][0])
    return len(new)*len(K), paid, replies, m[-1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
