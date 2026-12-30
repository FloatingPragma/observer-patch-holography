"""Use four contacts at M to predict the independent work and order experiments."""

from collections import Counter
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "verify.py"))
BASE = LAB["BASE"]
M, W, K = LAB["M"], LAB["W"], LAB["K"]
LEFT, LAST = 32676868, 32674328
read, load = LAB["read"], LAB["load"]


def four(order, entries):
    """Only unmarked contacts on M's chart. The rule can fail if LAST outranks W."""
    assert len(entries) == 4 and all(t < 6 for t in entries)
    n = next(i for i, t in enumerate(entries) if t < 3)
    assert 1 <= n <= 3
    h = int(n == 1 or (n == 2 and entries[3] < 3))
    payers = [order[t-3] for t in entries[:n]]
    a = int(LEFT in payers)
    end = payers.index(W) if W in payers else len(payers)
    b = int(LAST in payers[:end])
    return (h, a, b), max(0, 2-h-a-b), (a ^ h, b ^ h)


def word(case, n, later=False):
    row = case["AB"]
    earlier = row["probe"].get(str(M), "") if later else ""
    return bytes.fromhex(earlier + row["later" if later else "clocks"][str(n)][str(M)])


def priority(panel, order, old, stats):
    chart = {int(k): row for k, row in panel["roster"].items()}
    assert tuple(chart[M][1]) == order
    good = order.index(W) < order.index(LAST)
    groups = panel["panels"]
    assert set(groups) == {f"{m}/{d}" for m in ("normal", "resident") for d in range(3)}
    for setting, group in groups.items():
        mode, door = setting.split("/")
        initial = {int(h): tuple(pair) for h, pair in old["tests"][mode]["first"].items()}
        initial[LAB["SIDE"]] = 0, int(door)
        assert group.keys() == LAB["FRESH"].keys()
        for key, case in group.items():
            rest = read(chart, initial, LAB["FRESH"][key], case["capture"])
            row = case["AB"]
            probes = BASE["PROBES"]
            loaded, price = LAB["price"](chart, rest, probes, row)
            brackets = LAB["check_brackets"](chart, rest, probes, row["brackets"])
            target = int(mode == "resident"), int(key[0] != "-"), int(key[1] != "-")
            assert set(row["clocks"]) == set(row["later"]) == {"12", "16"}
            for n in (12, 16):
                for later in (False, True):
                    if later:
                        read(chart, loaded, [K]*n, row["later"][str(n)])
                    else:
                        read(chart, rest, probes + [K]*n, row["clocks"][str(n)])
                    answer = four(order, word(case, n, later)[:4])
                    failure = answer != (target, price, brackets)
                    vulnerable = key == "--" or (mode == "normal" and key in ("d-", "f-"))
                    assert failure == (not good and door == "1" and vulnerable)
                    stats["preferred" if good else "opposite"] += 1
                    if failure:
                        assert answer[1] == price-1 and answer[2] != brackets
                        stats["opposite miss"] += 1

    for n in (12, 16):
        for later in (False, True):
            blank = groups["normal/1"]
            assert (word(blank["--"], n, later) == word(blank["-f"], n, later)) == (not good)
            a, b = [word(groups[name+"/0"]["ff"], n, later) for name in ("normal", "resident")]
            assert a[:3] == b[:3] and a[3] != b[3]


def restored(panel, reset, conjugate, stats):
    chart = {int(k): row for k, row in panel["roster"].items()}
    order = chart[M][1]
    assert chart[W] == conjugate["chart"][str(W)]
    assert set(panel["panels"]) == {"normal/0", "resident/0"}
    classes = set()
    for setting, group in panel["panels"].items():
        h = int(setting == "resident/0")
        assert set(group) == set(LAB["FRESH"]) - {"df", "fd"}
        for key, case in group.items():
            origin = "local" if "d" in key else "flight"
            arms = "".join(c for c, k in zip("AB", key) if k != "-")
            name = origin + "/" + (arms or "blank")
            original = reset["tests"][origin][arms]
            assert case["capture"] == original["capture"] == conjugate["captures"][name]
            initial = {int(u): tuple(v) for u, v in original["first"].items()}
            caught = read(chart, initial, LAB["FRESH"][key], case["capture"])
            rest = read(chart, caught, [M]*h, {})
            row = case["AB"]
            probes = BASE["PROBES"]
            _, price = LAB["price"](chart, rest, probes, row)
            answers = []
            for sequence in ("AB", "BA"):
                trial = conjugate["trials"][f"{name}/{h}/1/{sequence}"]
                entries = list(LAB["contacts"](chart, W, trial["books"]))
                assert entries.count(("in", K)) == 2
                answers.append(LAB["METER"]["bracket"](entries))
            assert set(row["clocks"]) == {"13", "16", "19"}
            for n in (13, 16, 19):
                read(chart, rest, probes+[K]*n, row["clocks"][str(n)])
                prefix = word(case, n)[:4]
                target = h, int("A" in arms), int("B" in arms)
                assert four(order, prefix) == (target, price, tuple(answers))
                classes.add(prefix)
                stats["restored"] += 1
        for flight in ("f-", "-f", "ff"):
            assert group[flight]["AB"] == group[flight.replace("f", "d")]["AB"]
    assert len(classes) == 8
    if order == [LEFT, LAST, W]:
        table = [[word(group[key], 13)[:4].hex() for key in ("--", "f-", "-f", "ff")]
                 for group in (panel["panels"]["normal/0"], panel["panels"]["resident/0"])]
        assert table == [["05040105", "03050104", "04050105", "03040105"],
                         ["05010402", "03010502", "04010502", "03040102"]]
    a, b = (word(panel["panels"][setting]["ff"], 13) for setting in ("normal/0", "resident/0"))
    assert a[:3] == b[:3] and a[3] != b[3]


def check():
    stats = Counter()
    parent = HERE.parent
    paid = load(parent / "paid.json.gz")
    reset = load(parent / "reset.json.gz")
    brackets = load(parent / "conjugate_probe/books.json.gz")
    matched = load(HERE / "match.json.gz")
    panels = load(HERE / "priority.json.gz")
    for filename in ("priority.json.gz", "match.json.gz"):
        print(filename, sha256((HERE / filename).read_bytes()).hexdigest())
    assert set(matched) == set(panels) == {"3", "5"}
    for i, old in enumerate(paid):
        LAB["compare_widths"](matched["3"][i], matched["5"][i], i)
        for width in ("3", "5"):
            restored(matched[width][i], reset[i], brackets[f"{i}/normal"], stats)
            menu = panels[width][i]
            assert len(menu) == 6
            for order in permutations((W, LEFT, LAST)):
                trial = menu["/".join(map(str, order))]
                for home, row in trial["roster"].items():
                    if int(home) != M:
                        assert row[1] == sorted(row[0], reverse=not i)
                priority(trial, order, old, stats)
    assert stats == {"preferred": 2592, "opposite": 2592, "opposite miss": 192, "restored": 168}
    print(dict(stats))
    return stats


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
