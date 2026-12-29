"""Recover the three incoming reports even when the terminal spends change."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "read.py"))


def main():
    base = json.load(gzip.open(HERE.parent / "books.json.gz", "rt"))
    d = json.load(gzip.open(HERE / "books.json.gz", "rt"))
    original = json.load(gzip.open(HERE.parents[1] / "books.json.gz", "rt"))
    near = {int(u): v for u, v in original["near"].items()}
    pr = {int(u): v for u, v in original["priority"].items()}
    follows = run_path(str(HERE.parents[2] / "read.py"))["follow"]
    orders = defaultdict(set)
    for key, row in d["trials"].items():
        q, n, flip, slow = key.split("/")
        port = int(q)
        line = base["lines"][q].copy()
        if slow == "1":
            line["signal"] = line["slow"]
        inc = base["incoming"]
        h, f = inc["start"], inc["finish"]
        os, op = line["signal"], line["pilots"]["4"]
        oh, of = os[0], os[-1]
        trial = base["trials"][f"{q}/early/18/late/4/{flip}/0"] | {
            "pages": row["pages"]
        }
        joined = base | {
            "near": d["near"],
            "priority": d["priority"],
            "lines": {q: line},
        }
        prev, coasts, pilots = T["graphs"](
            joined, f"{q}/early/18/late/4/{flip}/0", trial
        )
        events = T["TopologicalSorter"](prev).static_order()
        paid = {}
        seen = Counter()
        paths = {}
        at = defaultdict(list)
        fin = []
        donors = {
            r: [(u, c + debit, n) for u, c, debit, n in ds] for r, ds in trial["grants"]
        }
        grants = defaultdict(list)
        for reason, rows in donors.items():
            for u, ord0, num in rows:
                if u == h:
                    labels = ["clock", "clear"] if num == 2 else ["target"]
                elif u == oh:
                    labels = ["local"]
                else:
                    labels = ["driver"]
                grants[u, ord0 + 1] += labels
        for u, i in events:
            if u == "grant":
                continue
            for label in grants.pop((u, i), []):
                at[u].append(label)
                paths[label] = [u]
            words = bytes.fromhex(row["pages"][str(u)])
            w = words[i - 1]
            if w < 3:
                v = d["near"][str(u)][w]
                if u == h and "clear" in at[u]:
                    name = "clear" if v == inc["sourceDump"] else "clock"
                elif u == of:
                    # Pool at this absorbing cup. We check that its subsequent
                    # payment cannot supply the first registered science delivery.
                    name = "change"
                    assert len(fin) >= 2
                else:
                    assert len(at[u]) == 1, (key, u, i, at[u])
                    name = at[u][0]
                if u != of:
                    at[u].remove(name)
                seen[u, v, "out"] += 1
                paid[u, v, seen[u, v, "out"]] = name
            else:
                priority = d["priority"][str(u)]
                if flip == "1" and u in (f, of):
                    priority = priority[::-1]
                v = priority[w - 3]
                seen[v, u, "in"] += 1
                name = paid[v, u, seen[v, u, "in"]]
                if u == of:
                    fin.append(name)
                else:
                    at[u].append(name)
                paths.setdefault(name, []).append(u)
        assert not grants
        native, amb, *_ = follows(original["trials"][f"1/{q}/0"], near, pr)
        assert len(native) == 1 and not amb
        core = native[0][1]
        assert (
            paths["target"] == inc["science"] + inc["lead"][1:] + list(core[0][1:]) + os
        )
        if port:
            assert paths["driver"] == list(core[1])
        assert paths["local"] == op
        pilot = inc["pilots"]["18"]
        tail = [inc["science"][-2], 1992]
        assert paths["clock"] == pilot + tail + row["relay"][1:]
        if row["relay"]:
            assert (
                row["relay"][0] == 1992
                and len(set(row["relay"])) == len(row["relay"]) == int(n) + 1
            )
        orders[q, n, slow].add(tuple(fin))
        # Keep even the positively bridged three-receipt records in both retimings.
        T["common_clock_control"](prev, coasts)
        for ratio in (T["Fraction"](1, 10), T["Fraction"](10)):
            T["fixed_duration_clock"](prev, coasts, pilots, ratio)
    first = ("clock", "local", "target")
    middle = ("local", "clock", "target")
    last = ("local", "target", "clock")
    assert all(orders["2", n, "0"] == {last} for n in ("17", "19", "21", "23", "25"))
    assert orders["2", "17", "1"] == {middle} and orders["2", "19", "1"] == {
        middle,
        last,
    }
    assert orders["2", "21", "1"] == {last}
    assert all(orders["0", n, "0"] == {first} for n in ("5", "9", "13", "15"))
    assert orders["0", "17", "0"] == {first, middle} and orders["0", "19", "0"] == {
        middle,
        last,
    }
    assert orders["0", "21", "0"] == {last}
    assert len(d["trials"]) == 44
    print(
        "44 physical bridge exposures: all paid, with unique target and clock funding up to reception."
    )
    print(
        "1813, relay 17: local→target→upstream on coast 8; local→upstream→target on coast 12."
    )


if __name__ == "__main__":
    assert __debug__
    main()
