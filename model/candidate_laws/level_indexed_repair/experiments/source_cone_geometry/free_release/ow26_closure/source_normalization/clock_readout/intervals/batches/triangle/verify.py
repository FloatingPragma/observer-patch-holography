"""Audit the new contacts. Read the detector before comparing forecasts."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRED = run_path(str(HERE / "predict.py"))
LAB = PRED["LAB"]


def check_history(panel, case, key):
    # The registered pair is now 8 and C. Check that the signed record is unchanged.
    for phase in ("formation", "pulse"):
        assert case[phase] == panel.source["cases"][key][phase]
    for phase, i, j in (("first", 0, 1), ("second", 1, 2), ("batch", 2, 27)):
        assert case[phase] == {str(panel.names[u]): tape for u, tape in panel.batch(key, i, j)}
    parts = [(case[phase], panel.roster)
             for phase in ("formation", "pulse", "first", "second", "batch")]
    for cut, label in ((4, "before"), (5, "after")):
        assert case[label] == [LAB["PEER"]["OLD"]["project"](parts[:cut], reader, peer)
                               for reader, peer in ((8, LAB["C"]), (LAB["C"], 8))]


def check_registration(panel, case, key):
    check_history(panel, case, key)
    a, b = case["before"]
    x, y = case["after"]
    assert (len(a), len(b), len(x), len(y)) == (1, 2 if key == "1" else 3, 16, 8)
    change = x[-1]-x[-2]
    assert x[-2:] == {"0": [4, 8], "1": [2, 5], "donor 1 plus ": [4, 5]}[key]
    assert change == {"0": 4, "1": 3, "donor 1 plus ": 1}[key]
    if key == "1":
        return change
    # Retain the original cut-based detector for the first two forecasts.
    return x[len(a)+14] - len(b)


def reader(data, panel):
    sites, roster = data["sites"], data["roster"]
    assert sites == sorted(PRED["READ"]["calibration"]())
    index = {u: n for n, u in enumerate(sites)}
    ports = [[index.get(v, -1) for v in x["doors"]+x["incoming"]]
             for x in (roster.get(str(u), dict(doors=[], incoming=[])) for u in sites)]
    for u in roster.keys() & panel.roster.keys():
        assert roster[u] == panel.roster[u]

    def issues(words):
        events = LAB["join"](words, ports)
        return [(sites[u], sites[v]) for u, v in events if u >= 0]

    return issues


def read(data, panel, labels):
    sites = data["sites"]
    issues = reader(data, panel)
    single, double = {}, {}
    assert set(data["cases"]) == set(labels.values())
    for key, case in data["cases"].items():
        r = check_registration(panel, case, key)
        assert labels[r] == key
        for u, words in zip(sites, case["singles"], strict=True):
            path = issues(words)
            at = u
            for origin, target in path:
                assert at == origin
                at = target
            single[r, u] = path
        assert data["active"] == [u for u in sites if single[r, u]]
        pairs = combinations_with_replacement(data["active"], 2)
        for (u, v), words in zip(pairs, case["doubles"], strict=True):
            double[r, u, v] = Counter(issues(words))
    return single, double


def by_address(data, key):
    return {data["sites"][h]: t for h, t in key}


def turns(panel):
    path = HERE / "turns.json.gz"
    assert sha256(decompress(path.read_bytes())).hexdigest() == (
        "99176f35dc2f039202cf30993608d18862f0cb4189969323f70bfc7587f0edb9")
    data = LAB["load"](path)
    issues = reader(data, panel)
    previous = []
    for r, key in PRED["LABELS"].items():
        case = data["cases"][key]
        first, more, all_at_once = [Counter(issues(case[tag])) for tag in ("three", "more", "four")]
        assert first + more == all_at_once and first.total() == 42
        assert all_at_once.total() == (60 if r == 5 else 56)
        assert Counter({v: n for (u, v), n in first.items() if u == 2}) == {
            7: 2, LAB["C"]: 2, 25: 2}
        assert sum(n for (u, _), n in more.items() if u == 2) == (2 if r == 5 else 1)
        previous.append((first, more, by_address(data, case["three"])))
    (f, g, x), (p, q, y) = previous
    assert f == p and g != q
    assert {u for u in x.keys() | y.keys() if x.get(u) != y.get(u)} == {2, LAB["C"], 30}


def verify_third(panel, single, double):
    lab = run_path(str(HERE / "third.py"))
    path = HERE / "third.json.gz"
    assert sha256(decompress(path.read_bytes())).hexdigest() == (
        "b7ba0f308a01a7fa6f49b112aef591ded8194791a25f8baf0605e42fa6b42dce")
    result = read(LAB["load"](path), panel, {3: "1"})
    assert result == lab["study"]()
    assert lab["check"](*result) == (
        "ca28a15dfea50361eddf0bc07a859bdd4f121de7044b88b79a55be8cbe27faa0")
    assert [len((single | result[0])[r, 25]) for r in (5, 2, 3)] == [19, 17, 7]
    assert {u for (_, u), flow in result[0].items() if single[2, u] != flow} == {
        4, 12, 18, 25, 29, 30}
    assert [sum(flow != double[r, u, v] for (_, u, v), flow in result[1].items())
            for r in (5, 2)] == [701, 485]
    return len(result[0]), len(result[1])


def check():
    path = HERE / "responses.json.gz"
    assert sha256(decompress(path.read_bytes())).hexdigest() == (
        "b11b3a710a286de850c6e4f63a1eb821ab89401688f068aae9d57f132eb3e0bf")
    panel = LAB["Panel"]()
    recorded = read(LAB["load"](path), panel, PRED["LABELS"])
    assert recorded == PRED["study"]()
    assert PRED["check"](*recorded) == (
        "0c861d3c5396e78f040d570050bfd835f5632ab075a7bc7e296586395936e849")
    single, double = recorded
    assert single[5, 7][:2] == [(7, 2), (2, 7)]
    assert single[2, 7][:2] == [(7, 2), (2, LAB["C"])]
    # The two single paths agree between preparations. Their paired result differs.
    assert all(single[5, u] == single[2, u] for u in (8, 15))
    assert [double[r, 8, 15].total() for r in (5, 2)] == [27, 25]
    extra = double[2, 8, 15].copy()
    extra.update(((2, 7), (7, 2)))
    assert double[5, 8, 15] == extra
    active = sorted(x for r, x in single if r == 5 and single[r, x])
    for u, v in combinations_with_replacement(active, 2):
        differs = double[2, u, v] != double[5, u, v]
        for r in (2, 5):
            assert differs == any(x == 2 for x, _ in double[r, u, v])
    turns(panel)
    extra_sites, extra_pairs = verify_third(panel, single, double)
    return len(single)+extra_sites, len(double)+extra_pairs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
