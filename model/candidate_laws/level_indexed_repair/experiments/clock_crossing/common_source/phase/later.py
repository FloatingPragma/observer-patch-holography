"""Preserve the two failures, add one witness and test the next gaps."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path


T = run_path(str(Path(__file__).with_name("transfer.py")))
F = T["F"]
WIDER = T["WIDER"]
REPORTERS = T["REPORTERS"]


def check():
    rotation = F["RACE"] / "rotation"
    roster, setups = F["load"](rotation / "matched.json.gz",
                               "25e3bbf4d0e3856dc0286f52ac0a65e004cb60f5bf0bc05b84366276253e90ea")
    roster = {int(k): v for k, v in roster.items()}
    systems, span = T["calibrate"](roster, setups, WIDER)
    for key in T["SETUPS"]:
        for name, (words, _) in setups[key][1].items():
            for _, gaps in T["runs"](int(name), words, roster, keep=WIDER):
                for delta, _, terms in gaps:
                    assert T["predict"](systems, delta) is not None
                    span.add(terms, 0)
    assert len(span.rows) == 23

    registrations = F["load"](rotation / "reporters.json.gz",
                              "fca7bac2528abac0a2cac8c47d8d0bce483dfb37506e8625ab8a62245fffe5a5")
    menu = F["load"](rotation / "launches.json.gz",
                     "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534")
    assert set(registrations) == {F["A"], F["C"]}
    a = {int(k): v for k, v in menu[F["A"]][2].items()}
    assert not set(WIDER) & set(REPORTERS)
    for label in registrations:
        assert all(menu[label][2][str(h)] == roster[h] for h in WIDER)
        words = registrations[label]["92"][1]
        gaps = dict(T["runs"](92, words, a, keep=WIDER))
        delta, _, terms = gaps[65][0]
        assert T["predict"](systems, delta) is None
        assert span.read(terms) is None

    # One extra calibration on A only, without reading any of the marks.
    graph = {u: a[u][0] for u in menu[F["A"]][1]}
    meters = [F["Grid"](F["Meter"](graph, v), 9) for v in (None, *REPORTERS)]
    words = registrations[F["A"]]["92"][1]
    delta, bills, terms = dict(T["runs"](92, words, a, meters, WIDER))[65][0]
    assert bills == [38, 2, 2, 1, 1, 1, 2]
    for k, system in enumerate(systems):
        assert system.add(delta, bills[0] + (bills[k] if k else 0))
    assert span.add(terms, 0)

    counts = Counter()
    seen = defaultdict(set)
    for label, shots in registrations.items():
        contacts = {int(k): v for k, v in menu[label][2].items()}
        for name, (base, words, marks) in shots.items():
            root = int(name.split(",")[-1])
            runs = T["runs"](root, words, contacts, keep=WIDER, extended=True)
            for j, (u, gaps) in enumerate(runs):
                reports = marks[6*j:6*j+6]
                assert all(len(r) == len(gaps)+1 for r in reports)
                for i, (delta, _, terms) in enumerate(gaps):
                    pred = T["predict"](systems, delta)
                    observed = tuple(max(m[i+1], b)-max(m[i], b)
                                     for m, b in zip(reports, base, strict=True))
                    expected = sum(terms.values()), observed
                    key = frozenset((edge, v) for edge, v in delta.items() if v)
                    seen[key].add(expected)
                    free = span.read(terms) is None
                    if not free:
                        assert pred == expected
                    if i < 2:
                        assert not free
                        counts["initial"] += 1
                        continue
                    counts["later"] += 1
                    counts["outside"] += int(free)
                    if pred is None:
                        counts["abstain"] += 1
                        continue
                    counts["wrong length"] += int(pred[0] != expected[0])
                    counts["wrong credits"] += sum(x != y for x, y in
                                                    zip(pred[1], observed, strict=True))
                    counts["tried"] += 1
    counts["ambiguous"] = sum(len(v) > 1 for v in seen.values())
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
