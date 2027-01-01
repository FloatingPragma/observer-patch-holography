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


def check_registration(panel, case, key):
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
    a, b = case["before"]
    x, y = case["after"]
    assert (len(a), len(b), len(x), len(y)) == (1, 3, 16, 8)
    return x[len(a)+14] - len(b)


def read(data, panel):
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

    single, double = {}, {}
    assert set(data["cases"]) == set(PRED["LABELS"].values())
    for key, case in data["cases"].items():
        r = check_registration(panel, case, key)
        assert PRED["LABELS"][r] == key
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


def check():
    path = HERE / "responses.json.gz"
    assert sha256(decompress(path.read_bytes())).hexdigest() == (
        "b11b3a710a286de850c6e4f63a1eb821ab89401688f068aae9d57f132eb3e0bf")
    recorded = read(LAB["load"](path), LAB["Panel"]())
    assert recorded == PRED["study"]()
    assert PRED["check"](*recorded) == (
        "0c861d3c5396e78f040d570050bfd835f5632ab075a7bc7e296586395936e849")
    single, double = recorded
    assert single[5, 7][:2] == [(7, 2), (2, 7)]
    assert single[2, 7][:2] == [(7, 2), (2, LAB["C"])]
    # The two single paths agree between preparations. Their paired result differs.
    assert all(single[5, u] == single[2, u] for u in (8, 15))
    assert double[5, 8, 15] != double[2, 8, 15]
    return len(single), len(double)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
