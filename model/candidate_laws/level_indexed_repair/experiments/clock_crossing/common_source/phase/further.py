"""Identify the ticket counts on the measured span, then test later receipts."""

from collections import Counter
from pathlib import Path
from runpy import run_path


T = run_path(str(Path(__file__).with_name("transfer.py")))
F = T["F"]
REPORTERS = T["REPORTERS"]
PANEL = (3, 5, 10, 12, 18, 19, 21, 23, 25, 27, 40, 59, 61, 63, 65, 67, 69, 86,
         90, 119, 123, 127, 129, 164)


def learn():
    rotation = F["RACE"] / "rotation"
    archive = F["load"](rotation / "reporters.json.gz",
                        "fca7bac2528abac0a2cac8c47d8d0bce483dfb37506e8625ab8a62245fffe5a5")
    menu = F["load"](rotation / "launches.json.gz",
                     "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534")
    assert not set(PANEL) & set(REPORTERS)
    full, limited, narrow, hidden = (T["Prices"]() for _ in range(4))
    meters = [T["Prices"]() for _ in range(7)]
    controls = {}
    seen = 0
    for label, shots in archive.items():
        contacts = {int(k): v for k, v in menu[label][2].items()}
        outside = set(contacts) - set(REPORTERS) - set(F["READERS"])
        for name, (base, words, marks) in shots.items():
            root = int(name.split(",")[-1])
            runs = T["runs"](root, words, contacts, keep=PANEL, extended=True)
            for j, (u, gaps) in enumerate(runs):
                reports = marks[6*j:6*j+6]
                for i, (delta, _, terms) in enumerate(gaps):
                    advances = [max(m[i+1], b)-max(m[i], b)
                                for m, b in zip(reports, base, strict=True)]
                    n = sum(terms.values())
                    assert Counter(T["project"](terms, contacts, PANEL)) == delta
                    small = T["project"](terms, contacts, T["WIDER"])
                    other = T["project"](terms, contacts, outside)
                    full.add(terms, 0)
                    limited.add(delta, 0)
                    narrow.add(small, 0)
                    hidden.add(other, 0)
                    for m, value in zip(meters, [n, *advances], strict=True):
                        m.add(delta, value)
                    if label == F["A"] and name in ("40", "63", "10", "119"):
                        controls[name, u, i] = small, other, n, advances
                    seen += 1
    assert seen == 476 and len(full.rows) == len(limited.rows) == 37
    assert (len(narrow.rows), len(hidden.rows)) == (26, 31)
    a, b = controls["40", 65, 2], controls["63", 65, 2]
    assert a[0] == b[0] and (a[2], b[2]) == (4, 8)
    a, b = controls["10", 21, 0], controls["119", 21, 1]
    assert a[1] == b[1] and a[2] == b[2] == 2 and a[3] != b[3]
    return full, meters


def check():
    full, systems = learn()
    roster, setups = F["load"](F["RACE"] / "rotation/matched.json.gz",
                               "25e3bbf4d0e3856dc0286f52ac0a65e004cb60f5bf0bc05b84366276253e90ea")
    roster = {int(k): v for k, v in roster.items()}
    graph = {u: n[0] for u, n in roster.items()}
    meters = [F["Grid"](F["Meter"](graph, v), 10) for v in (None, 8)]
    counts = Counter()
    for key in T["SETUPS"]:
        for name, (words, marks) in setups[key][1].items():
            runs = T["runs"](int(name), words, roster, meters, PANEL, True)
            for u, gaps in runs:
                m = marks[str(u)][0]
                assert len(m) == len(gaps)+1
                for i, (delta, bills, terms) in enumerate(gaps[2:], 2):
                    counts["later"] += 1
                    expected = sum(terms.values()), max(54, m[i+1])-max(54, m[i])
                    assert tuple(bills) == expected
                    value = systems[0].read(delta), systems[2].read(delta)
                    free = full.read(terms) is None
                    counts["outside"] += int(free)
                    if not free:
                        assert value == expected
                    if None in value:
                        counts["abstain"] += 1
                        continue
                    counts["wrong length"] += int(value[0] != expected[0])
                    counts["wrong credits"] += int(value[1] != expected[1])
                    counts["tried"] += 1
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
