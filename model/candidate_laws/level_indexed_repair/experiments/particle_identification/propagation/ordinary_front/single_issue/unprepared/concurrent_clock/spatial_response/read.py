"""Read bilateral payees and test the rank of the held spatial responses."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def check_ticket(t, chart):
    u, v, word, receipt, debit, credit = t
    assert debit > 0 and credit > 0 and v is not None
    assert 0 <= word % 8 < 3 and 3 <= receipt % 8 < 6 and word >> 3 == receipt >> 3
    assert chart[u][0][word % 8] == v and chart[v][1][receipt % 8 - 3] == u


def audit():
    r = load(HERE / "books.json.gz")
    chain = r["stations"]
    sites = chain[:-1]
    chart = r["chart"]
    n = len(sites)
    assert n == 18 and len(set(chain)) == 19
    original = load(HERE.parents[1] / "seeds202.json.gz")["1480"]["lastWalk"]
    assert r["opening"] == original[330] and r["route"] == original[331:349]
    assert r["opening"][1] == chain[0] and r["opening"][-1] == 803
    assert r["route"][-1][-1] == 1380
    for i, t in enumerate(r["route"]):
        check_ticket(t, chart)
        assert t[:2] == chain[i : i + 2] and t[2] >> 3 == 31

    standards = {}
    for u, v in zip(sites, chain[1:], strict=True):
        turns = r["standards"][u]
        assert len(turns) == 3 and all(t[0] == u for t in turns)
        for t in turns:
            check_ticket(t, chart)
        labels = tuple(t[1] for t in turns)
        words = [t[2] % 8 for t in turns]
        debits = [t[4] for t in turns]
        assert words == [(words[0] + k) % 3 for k in range(3)]
        assert debits == [debits[0] + k for k in range(3)]
        assert len(set(labels)) == 3 and labels[0] == v
        standards[u] = labels

    def read_jobs(panel):
        assert set(panel) == set(sites)
        result = []
        for u in sites:
            (one,) = panel[u]
            check_ticket(one, chart)
            assert one[0] == u and one[2] >> 3 == 31
            result.append(standards[u].index(one[1]))
        return tuple(result)

    measured = [read_jobs(x) for x in r["natural"]]
    assert len(measured) == n + 1 and measured[0] == (0,) * n
    differences = [
        tuple(b - a for a, b in zip(first, second, strict=True))
        for first, second in zip(measured[:-1], measured[1:], strict=True)
    ]
    # These independent unit vectors give the rank and a basis, without a numerical tolerance.
    assert differences == [tuple(int(i == j) for i in range(n)) for j in range(n)]
    for i, stopped in enumerate(r["stopped"], 1):
        assert stopped["live"]["intake"] == r["route"][i - 1]
        assert not stopped["off"]["intake"]
        assert read_jobs(stopped["live"]["jobs"]) == measured[i]
        assert read_jobs(stopped["off"]["jobs"]) == measured[0]
    assert len(r["stopped"]) == n
    held = r["held"]
    assert held["observers"] == [sites[0], sites[-1]]
    incoming = Counter()
    for t in held["tickets"]:
        check_ticket(t, chart)
        assert t[0] not in chain
        incoming[t[1]] += 1
    for u, (c, d), (c2, d2) in zip(
        held["observers"], held["before"], held["after"], strict=True
    ):
        assert c2 == c + 2 and d2 == d and incoming[u] == 2
    assert read_jobs(held["jobs"]) == measured[9]
    for kind, degree, want in (
        ("quadrature", 2, Fraction(1, 81)),
        ("intensity", 3, Fraction(5, 432)),
    ):
        lower_squared = Fraction(n - degree, 4 * n * n)
        assert lower_squared == want, kind
    print(
        "18 signed independent increments. Every live stop agrees, every dark stop gives the baseline."
    )
    print(
        "Two independent paid receiver ticks preserve the registered pattern. Rank ceilings 2 and 3."
    )
    return [sum(x) for x in measured]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
