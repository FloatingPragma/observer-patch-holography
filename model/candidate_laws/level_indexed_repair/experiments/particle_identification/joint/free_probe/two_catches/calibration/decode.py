"""Decode price from the catch and fresh reports using only the lower-dose references."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
tests = run_path(str(HERE / "read.py"))
reader = tests["reader"]
p = reader["p"]
load = p["load"]
PANEL = run_path(str(HERE / "inverse.py"))["PANEL"]


def post_doors(six, fore, opening):
    predictions = {}
    for k, (_, _, path) in fore.items():
        added = p["inlets"][int(k[0])]
        prep, (first, probe) = six[k[1:]]
        ready = {u: h for u, (_, h) in opening.items()}
        for history in (prep, first, probe[str(added)]):
            for site, word in history.items():
                u = int(site)
                last = next((v for v in reversed(bytes.fromhex(word)) if v < 3), None)
                if u in ready and last is not None:
                    ready[u] = (last + 1) % 3
        for u, v in zip(path, path[1:]):
            if u in ready:
                ready[u] = (p["lab"]["chart"](u).index(v) + 1) % 3
        predictions[k] = ready
    return predictions


def certify(opening, states, fore, panel):
    # Two bits per door as two disjoint bit sets; any different local answer sets its bit.
    sites = sorted(opening)
    mask = {
        k: tuple(
            sum(1 << i for i, u in enumerate(sites) if row[u] == n) for n in (1, 2)
        )
        for k, row in states.items()
    }
    by_stop = defaultdict(list)
    for k, (_, _, path) in fore.items():
        by_stop[path[-1]].append(k)
    differences = set()
    for menus in by_stop.values():
        for a, b in combinations(menus, 2):
            if tests["price"](a) == tests["price"](b):
                continue
            differences.add((mask[a][0] ^ mask[b][0]) | (mask[a][1] ^ mask[b][1]))
    mandatory = sum(i for i in differences if i.bit_count() == 1)
    selected = sum(1 << sites.index(u) for u in panel)
    assert mandatory.bit_count() == 8 and mandatory & selected == mandatory
    assert any(not mandatory & x for x in differences)
    assert all(selected & x for x in differences)
    return [u for i, u in enumerate(sites) if mandatory >> i & 1]


def main():
    survey = load(HERE / "survey.json.gz")
    six = load(HERE / "six.json.gz")
    forecast = load(HERE / "forecast.json.gz")
    observed = load(HERE / "inverse.json.gz")
    seven = load(HERE / "seven.json.gz")
    sites = run_path(str(HERE / "survey.py"))["sites"]()
    assert set(survey) == set(six) == set(forecast) == set(observed) == set(seven)
    for mode, stops in forecast.items():
        opening = reader["opening"](survey[mode], sites)
        states = post_doors(six[mode], stops, opening)
        mandatory = certify(opening, states, stops, PANEL)
        catalogue = {}
        for k, state in states.items():
            symbol = (stops[k][2][-1], tuple(state[u] for u in PANEL))
            assert symbol not in catalogue
            catalogue[symbol] = k
        assert set(observed[mode]) == set(seven[mode]) == set(stops)
        for hidden, new in observed[mode].items():
            _, (_, probe) = seven[mode][hidden]
            # No funding information or true label enters the lookup.
            stop = reader["end"](probe[str(p["L"])], p["L"])
            symbol = (
                stop,
                tuple(
                    next(k for k in bytes.fromhex(new[str(u)]) if k < 3) for u in PANEL
                ),
            )
            decoded = catalogue[symbol]
            assert decoded == hidden and tests["price"](decoded) == tests["price"](
                hidden
            )
        print(
            mode,
            len(catalogue),
            "symbols",
            len(states),
            "prices recovered",
            "eight forced doors",
            mandatory,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
