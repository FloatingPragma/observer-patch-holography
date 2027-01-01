"""Bracket the 7→18→7 turn with two intervals on 18, and test a separate pilot on 9."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

Q = run_path(str(Path(__file__).with_name("race.py")))
R, F = Q["R"], Q["F"]
tick, book, at_cut = Q["tick"], Q["journal"], Q["at_cut"]


def read(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def paid(row, u, v, ordinal):
    src, dst = book(row, u), book(row, v)
    issue, = [e for e in src if e["kind"] == "debit" and e["peer"] == dst[0]["owner"]
              and e["contact"][2] == ordinal]
    got, = [e for e in dst if e.get("contact") == issue["contact"]]
    assert got["kind"] == "credit" and got["peer"] == src[0]["owner"]
    return tick(issue), tick(got)


def cost(p):
    # Two-element keys are flights. Triples are intermediate waits.
    return Q["edges"](p) + Q["turns"](p)


def difference(x, *terms):
    result = x.copy()
    for term in terms:
        result.subtract(term)
    return result


def check(label, rows, prior, panel):
    roster = {int(k): v for k, v in panel["roster"].items()}

    def path(u, word):
        return F["R"]["route"](u, word, roster, panel["sink"])[0]

    a, b = (rows[f"21-{u}-1"] for u in (33, 52))
    routes = {}
    for key, count, donor, _ in F["trials"](label):
        if count == 20:
            routes[key] = [path(u, tape) if tape else []
                           for u, tape in zip((donor, 7, 20), rows[key]["words"], strict=True)]
    R["compare"](rows, routes)
    Q["echoes"](routes)
    x, y = (routes[f"21-{u}-1"][1] for u in (33, 52))
    for row in (a, b):
        assert paid(row, 7, 18, 53) == (139, 103) and paid(row, 18, 7, 35) == (103, 140)
        assert paid(row, 7, 16, 54) == (140, 126) and paid(row, 16, 7, 43) == (127, 141)
        assert paid(row, 18, 7, 36) == (106, 142)
        assert paid(row, 9, 18, 24) == (70, 97) and paid(row, 18, 9, 34) == (99, 71)
        r9 = [e for e in book(row, 9) if e["kind"] == "credit" and tick(e) in (70, 76)]
        assert len(r9) == 2 and r9[0]["peer"] == r9[1]["peer"]
    assert x[5:9] == [16, 7, 18, 35] and x[80:83] == [35, 18, 7]
    assert [i for i, u in enumerate(x) if u == 18] == [7, 51, 81]
    assert y[80:83] == [7, 18, 7]

    # Load only the final five pre-cut paths and date their local events backwards.
    shots = prior["train"]["shots"][35:40]
    assert [s["grant"][0] for s in shots] == [20, 7, 20, 7, 20]
    old = [path(s["grant"][0], s["books"]) for s in shots]
    assert old[3][old[3].index(18)-1:old[3].index(18)+2] == [7, 18, 7]
    assert old[3].count(18) == 1 and 18 not in old[4] and 18 not in routes["21-33-1"][0]
    assert at_cut(a, 18) == 103
    r = old[0]
    visits = [i for i, u in enumerate(r) if u == 9]
    start = at_cut(a, 9) - sum(p[1:].count(9) for p in old)
    assert start == 68
    i, j = visits[70-start-1], visits[71-start-1]
    assert r[i-1:i+2] == y[43:46] == [2, 9, 18]
    assert r[j-1:j+1] == y[51:53] == [18, 9]

    a1, b1 = cost(x[:7]), cost(y[:81])
    a2, b2 = cost(x[6:83]), cost(y[80:83])
    # H minus the unpriced gap at 7. U includes the wait after receipt 104.
    h = difference(cost([7, 18, 7]) + cost(x[:8]), Counter([(7, 18)]))
    u = cost(x[7:82]) + Counter([(7, 18, 35)])
    residual = difference(h + a2, u, b2, a1)
    assert residual == Counter([(7, 18), (18, 7), (16, 7, 18), (35, 18, 7)])
    assert sum(n for key, n in u.items() if len(key) == 2) == 74 and u[9, 18, 9] == 1

    # Identical initial waits at 9 cancel in the second comparison.
    early, late = cost(r[i:j+1]), cost(y[44:53])
    residual9 = difference(early + b1, late, a1)
    assert all(n >= 0 for n in residual9.values())
    bound = sum(n for key, n in residual9.items() if len(key) == 2)
    assert bound == (136 if label == "4,1,1,0,0" else 142)

    for k in (0, 1000):
        waits = {(33, 52, 33): 74, (9, 18, 9): 6, (7, 18, 7): 80+k, (7, 18, 35): k}

        def total(c):
            return sum(n*(1 if len(key) == 2 else waits.get(key, 0)) for key, n in c.items())

        assert total(a1) == total(b1) == 80 and total(a2) == total(b2) == 82+k
        assert total(cost(x[50:53])) == total(late) == 8
        assert total(u) == 80+k and total(h) == 162+k
        assert total(early)-total(late) == bound+k
    print(label, "18 first span minus next two >= 82 f. 9 earlier minus later >=", bound, "f")


def main():
    data = read(Q["RACE"] / "books.json.gz", R["DIGEST"])
    old = read(F["OLD"] / "books.json.gz",
               "0a0073765131e57ded9c6e820ca64b99bd009e5964a81e4dafb54a374cb37aa4")
    panels = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    assert data.keys() == panels.keys() == old["pairs"].keys() and len(data) == 3
    for label, rows in data.items():
        check(label, rows, old["pairs"][label], panels[label])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
