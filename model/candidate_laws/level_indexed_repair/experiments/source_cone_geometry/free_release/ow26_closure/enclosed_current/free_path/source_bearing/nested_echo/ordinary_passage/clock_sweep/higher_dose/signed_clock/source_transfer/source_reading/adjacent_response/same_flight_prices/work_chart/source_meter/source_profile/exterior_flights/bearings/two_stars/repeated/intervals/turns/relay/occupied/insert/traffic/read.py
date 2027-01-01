"""Replay both interventions. Work only with local entries and matched doors for timing."""
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
DIGEST = "7e5f72e6dfba57ec5f25c8fe0d7988ed10ee457e75ac9022432dd40b4ca6f6d1"


def paths(panel):
    """Check both paths for the finite extension argument, including the empty slot."""
    ports = {int(u): row for u, row in panel["roster"].items()}
    for path in ((16, 29, 48, 73, 50, 77, 106, 143, 182, 229),
                 (33, 54, 75, 104, 137, 102, 139, 178, 225, 182, 229)):
        for u, v in zip(path, path[1:]):
            assert v in ports[u][1] and u in ports[v][0]
            assert len(set(ports[v][0])) == 3 and len(set(ports[v][1])) == 3
        assert panel["sink"] in ports[path[-1]][0] and -1 in ports[path[-1]][1]


def spans(row, early, full):
    u, v = [bytes.fromhex(row["words"][s]) for s in ("16", "33")]

    def positions(w, code):
        return [i for i, c in enumerate(w, 1) if c == code]
    # Each incoming 3 at 33 is from 16. Each 5 at 16 is from 33.
    send16, take33 = positions(u, 1), positions(v, 3)
    send33, take16 = positions(v, 1), positions(u, 5)
    assert len(send16) == len(take33) and len(send33) == len(take16)
    # End of incoming group identified from the reader's next issue.
    V = [i + next(a for a, c in enumerate(v[i:]) if c < 3) for i in take33[:171]]
    U = take16[int(early):int(early)+172]
    assert U[86] == row["cuts"]["16"] == 522+early
    assert V[85]+3 == row["cuts"]["33"] == 485+early
    for j in range(171 if full else 86):
        assert U[j] < send16[j] < U[j+1]
        assert take33[j] <= V[j] < send33[j+1+early]
        assert U[j+1] == take16[j+1+early]
        assert u[U[j]] < 3 and u[U[j+1]] < 3
        assert sum(c < 3 for c in u[U[j]:U[j+1]]) == 3
        assert U[j+1]-U[j] == 6

    def totals(w):
        return sum(c >= 3 for c in w), sum(c < 3 for c in w)

    assert totals(v[V[0]:V[85]]) == (219, 255)
    later = totals(v[V[85]:V[170]])
    assert later == ((255, 255) if full else (206, 217-int(early)))
    direct = R["direct_marks"](row)
    n = sum(c == 4 for c in bytes.fromhex(row["words"]["7"])[:row["cuts"]["7"]])
    assert n == 87
    forecast = [343+early+3*j for j in range(85)]
    correct = [a == b for a, b in zip(direct[n:n+85], forecast, strict=True)]
    good = 85 if full else (29 if early else 32)
    assert correct == [True]*good+[False]*(85-good)
    if full:
        assert totals(u[U[85]:U[170]]) == (255, 255)
        assert all(v[V[j]+3:V[j+1]] == bytes((3, 4, 5)) for j in range(85, 170))
        counts = [totals(v[V[0]:i]) for i in V]
        assert [d for c, d in counts] == list(range(0, 511, 3))
        return tuple(c for c, d in counts)


def bounds(counts):
    # r = duration per unit at 33 relative to 16. Test the exact receipt error.
    assert [counts[i] for i in (0, 83, 85, 170)] == [0, 213, 219, 474]
    r = F(510, 474)
    z = [3*j-r*m for j, m in enumerate(counts)]
    assert z[0] == z[170] == min(z) and z[83] == max(z)
    error = (max(z)-min(z)-3)/(2*(1+r))
    assert error == F(1329, 328)
    # beta is the weight on receipts. The remaining weight is on issues.
    # Two boundary points saturate the inequalities for (0,83) and (83,170).
    for t, beta in ((F(52, 53), F(85, 318)), (F(262, 257), -F(425, 1542))):
        h = [3*j*(t-1)+beta*(3*j-m) for j, m in enumerate(counts)]
        assert max(h)-min(h) == abs(h[83]) == 4*t+1 and h[0] == h[170] == 0
    # Exact issue dates and an alternative mixed reading even with zero error.
    for beta in (0, F(1, 20)):
        for j, m in enumerate(counts):
            assert 3*j < 3*j+2-beta*(3*j-m) < 3*(j+1)
    return error


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    old = R["load"]("books.json.gz", R["DIGEST"])
    assert set(data) == set(old)-{R["CHANGED"]}
    deliveries, predictions, series = 0, 0, set()
    for name, panel in data.items():
        paths(panel)
        assert panel["roster"]["16"] == [[29, 33, 7], [7, 29, 33]]
        assert panel["roster"]["33"] == [[52, 16, 54], [16, 52, 54]]
        assert panel["roster"]["7"][1][1] == 16
        for field in ("opening", "roster"):
            assert all(panel[field][k] == v for k, v in old[name][field].items())
        for arm, row in panel["arms"].items():
            when, which = arm.split("-")
            early, full = when == "early", which == "full"
            prior = old[name]["arms"][when]
            for u, i in row["cuts"].items():
                assert row["words"][u][:2*i] == prior["words"][u][:2*i]
            extra = dict.fromkeys((7, 29, 52, 54) if full else (7, 29), 255)
            assert R["replay"](panel, early, 48, follow=(522+early, extra))[0] == row
            deliveries += sum(c >= 3 for w in row["words"].values() for c in bytes.fromhex(w))
            counts = spans(row, early, full)
            if full:
                series.add(counts)
                predictions += 85
    assert len(series) == 1 and predictions == 340
    return deliveries, predictions, bounds(series.pop())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
