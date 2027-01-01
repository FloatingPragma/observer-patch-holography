"""Read the same pair of clocks at 104, then compare the receivers' journals."""
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "bounds.py"))
DIGEST = "69fb11692564027d8ca5db24b2583fa0e5239e9d2d0275a10343b85441f679a2"


def dump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def sends(t, side, n):
    return t["kind"] == "debit" and t["contact"][1:] == [side, n]


def forecast(prefix):
    """Stop at 104's thirtieth issue through door zero."""
    previous = None
    mark = None
    for event in prefix:
        if event["kind"] == "credit":
            mark = event["latestForeignCredit"]
        if sends(event, 0, 29):
            previous = event["clock"]["credit"], mark
        if sends(event, 0, 30):
            local = event["clock"]["credit"] - previous[0]
            phase = (mark - previous[1]) % 3
            return local, phase, min(phase - 1, int(local > 3))
    raise ValueError("The closing issue is missing.")


def find(rows, match):
    event, = (t for t in rows if match(t))
    return event


def delivery(books, u, v, n):
    issue = find(books[u], lambda t: sends(t, 0, n))
    received = find(books[v], lambda t: t.get("contact") == issue["contact"])
    assert received["kind"] == "credit"
    assert issue["peer"] == received["owner"] and received["peer"] == issue["owner"]
    return issue, received


def observed(books):
    _, arrive = delivery(books, 104, 141, 30)
    relay, before = delivery(books, 141, 180, 22)
    assert arrive["version"] < relay["version"]
    assert before["clock"]["credit"] in (38, 39)
    _, left = delivery(books, 141, 180, 23)
    _, right = delivery(books, 227, 180, 8)
    assert {left["clock"]["credit"], right["clock"]["credit"]} == {40, 41}
    start, end = sorted([left["version"], right["version"]])
    between = books[180][start+1:end]
    assert len(between) <= 1 and all(t["kind"] == "debit" for t in between)
    if not between:
        assert left["version"] < right["version"]
        return 0
    return 1 if right["version"] < left["version"] else -1


def prove(cut):
    for x, (y, z, w) in B["cases"]():
        B["bound"](cut, x, y, z, w)
        phase = (113+x-3*w - (106+4*y)) % 3
        local = 90+z-w - (87+y)
        assert min(phase-1, int(local > 3)) == x*z-y


def control(books):
    # The attempted transfer to a second receiver uses only the opening
    # issue's local credit. It was chosen on the four unit-budget arms.
    predicted = find(books[104], lambda t: sends(t, 0, 29))["clock"]["credit"] == 88
    a, b = [t for t in books[192] if t["kind"] == "credit"][-2:]
    assert (a["clock"]["credit"], b["clock"]["credit"]) == (24, 25)
    pair = a["gateway"], b["gateway"], b["version"]-a["version"]-1
    assert pair in ((0, 7, 0), (7, 0, 2))
    return predicted, pair == (0, 7, 0)


def affine_test(left, right):
    """Two previous transfers fix each map in the two matching prefixes."""
    for u, numbers in ((141, (20, 21, 23)), (227, (6, 7, 8))):
        assert left[u] == right[u]
        early, late, _ = [delivery(left, u, 180, n)[1] for n in numbers]
        assert any(t["kind"] == "debit" for t in left[180][early["version"]+1:late["version"]])
        assert late["clock"]["credit"] < 40
    a, b = left[180], right[180]
    first = next(t["version"] for t in a if t["clock"]["credit"] == 40)
    assert a[:first] == b[:first]
    assert (observed(left), observed(right)) == (0, 1)


def check_controls(books):
    """An equal-budget pair defeats any rule on five specified prefixes."""
    assert set(books) == {7, 48, 81}
    assert all(forecast(b[104]) == (4, 1, 0) for b in books.values())
    assert {u: observed(b) for u, b in books.items()} == {7: 0, 48: -1, 81: 1}
    a, b = books[7], books[81]
    assert a[104] != books[48][104]
    for u in (104, 79, 141, 227):
        assert a[u] == b[u]
    assert a[79][-1]["clock"]["credit"] == 113
    assert [t["latestForeignCredit"] for t in a[104] if t["kind"] == "credit"][-1] == 113
    first = next(t["version"] for t in a[180] if t["clock"]["credit"] == 40)
    assert a[180][:first] == b[180][:first]


def verify(data):
    pool = data["objects"]
    assert all(sha256(dump(value)).hexdigest() == key for key, value in pool.items())
    assert set(data["panels"]) == {
        f"{name}/{e}" for name, e in product(("3,3,0,0,0", "4,0,1,0,1"), (0, 1))
    }
    for panel in data["panels"].values():
        prove(pool[panel["cut"]])
        check_controls({int(k): {int(u): pool[j] for u, j in r["books"].items()}
                        for k, r in panel["controls"].items()})
        counts, other, examples = Counter(), Counter(), {}
        grants = set()
        other_answers, ordinary, reports = (defaultdict(set) for _ in range(3))
        for run in panel["runs"]:
            path = tuple(map(tuple, run["grants"]))
            assert path not in grants and len(run["tape"]) == 64
            grants.add(path)
            books = {int(u): pool[k] for u, k in run["books"].items()}
            local, phase, expected = forecast(books[104])
            answer = observed(books)
            assert expected == answer
            counts[phase, local, answer] += 1
            other[control(books)] += 1
            other_answers[run["books"]["104"]].add(control(books)[1])
            plain = [{k: v for k, v in t.items() if k != "latestForeignCredit"}
                     for t in books[104]]
            ordinary[dump(plain)].add(answer)
            series = tuple(t["latestForeignCredit"] for t in books[104] if t["kind"] == "credit")
            reports[series].add(answer)
            if path[1:] == ((0, 0), (0, 1)) + ((0, 0),)*(len(path)-3):
                examples[path[0]] = books
        affine_test(examples[0, 0], examples[1, 0])
        assert Counter(map(len, grants)) == {6: 24, 7: 128}
        assert counts == {(0, 2, -1): 12, (0, 3, -1): 24, (1, 2, 0): 6,
                          (1, 3, 0): 30, (1, 4, 0): 32, (2, 3, 0): 16, (2, 4, 1): 32}
        assert other == {(False, False): 32, (False, True): 60,
                         (True, False): 9, (True, True): 51}
        assert len(other_answers) == 8
        assert sum(len(s) == 2 for s in other_answers.values()) == 6
        assert len(ordinary) == 4 and sum(len(s) == 2 for s in ordinary.values()) == 3
        assert len(reports) == 8 and all(len(s) == 1 for s in reports.values())


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    verify(json.loads(raw))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("All 152 prefixes in each of four preparations. The second test misses 69.")
