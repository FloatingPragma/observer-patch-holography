"""Score frozen forecasts against held bilateral tickets and bound inverse ambiguity."""

from collections import Counter, defaultdict, deque
import hashlib
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "forecast.py"))
p = reader["p"]
lab = p["lab"]
inlets = p["inlets"]
SHA = "1c456eeb31bad55181997192264c4cfcf19cb0be102828f401fbe21112c94eff"


def read_track(books, source, reverse):
    issues = {
        int(u): deque(k for k in bytes.fromhex(word) if k < 3)
        for u, word in books.items()
    }
    paid = defaultdict(bytearray)
    u = source
    path = [u]
    while issues.get(u):
        h = issues[u].popleft()
        v = lab["chart"](u)[h]
        paid[u].append(h)
        if lab["working"](v):
            paid[v].append(3 + lab["previous"]["incoming"](v, reverse).index(u))
        u = v
        path.append(u)
    assert {str(v): w.hex() for v, w in paid.items()} == books
    return tuple(path)


def price(menu):
    return sum(lab["source"]["r"]["GAIN"][int(i)] for i in menu)


def score(mode, studies, registered):
    counts = Counter()
    inverse = defaultdict(set)
    pairs = defaultdict(set)
    endpoint = {}
    component = {
        label: next(k for k, v in p["menus"](7).items() if v == lab["source"][label])
        for label in ("B", "U", "D")
    }
    for k, (early, (first, probes)) in studies.items():
        distinct, naive, forecast = registered[k]
        path = read_track(probes[str(p["L"])], p["L"], mode == "opposite")
        before = read_track(first, p["C"], mode == "opposite")
        assert list(path) == forecast
        end = path[-1]
        counts["distinct"] += distinct is not None
        if distinct is not None:
            assert distinct == end
        counts["naive"] += naive == end
        endpoint[k] = end
        inverse[end].add(price(k))
        pairs[before, path].add(price(k))
    assert registered.keys() == studies.keys() == p["menus"](7).keys()
    assert counts["distinct"] == 223
    assert counts["naive"] == 53
    assert len(inverse) == 9
    for n, length, low, high in (
        ("B", 34, 15, 331),
        ("U", 66, 21, 195),
        ("D", 82, 82, 297),
    ):
        allowed = inverse[endpoint[component[n]]]
        assert (len(allowed), min(allowed), max(allowed)) == (length, low, high)
    assert price("0000022") == price("1111111") == 21
    assert endpoint["0000022"] == 33360951 and endpoint["1111111"] == 32674399
    print(
        mode,
        "all 330 paths correct; first lower-dose candidate right",
        counts["naive"],
        "times. Distinct whole path pairs",
        len(pairs),
        "sharp",
        sum(len(v) == 1 for v in pairs.values()),
    )


def main():
    assert hashlib.sha256((HERE / "forecast.json.gz").read_bytes()).hexdigest() == SHA
    registered = p["load"](HERE / "forecast.json.gz")
    held = p["load"](HERE / "seven.json.gz")
    assert registered.keys() == held.keys() and len(held) == 4
    for mode, rows in held.items():
        score(mode, rows, registered[mode])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
