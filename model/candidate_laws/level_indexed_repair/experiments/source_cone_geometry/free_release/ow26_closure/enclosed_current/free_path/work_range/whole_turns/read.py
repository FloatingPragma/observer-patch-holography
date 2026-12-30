"""Reconstruct held source admissions from three exterior books and one central count."""

from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
solve = run_path(str(HERE / "forecast.py"))["solve"]


def tickets(spec, inlets, trial, cuts, last):
    issued, received = Counter(), Counter()
    result = []
    ports = last.copy()
    for i, (site, word) in enumerate(zip(spec["sites"], trial["books"], strict=True)):
        tape = bytes.fromhex(word)
        funded = trial["funded"].get(str(site), [cuts[i], 0])
        assert funded[0] == cuts[i]
        stock = 1 + funded[1]
        counts = [0, 0, 0]
        for symbol in tape:
            if symbol < 3:
                assert stock > 1 and (ports[i] < 0 or symbol == (ports[i] + 1) % 3)
                ports[i] = symbol
                counts[symbol] += 1
                peer = spec["doors"][i][symbol]
                issued[site, peer] += 1
                stock -= 1
            else:
                assert symbol < 6
                peer = inlets[i][symbol - 3]
                assert peer in spec["sites"]
                received[peer, site] += 1
                stock += 1
        assert stock == 1
        result.append(counts)
    assert received == Counter({edge: n for edge, n in issued.items() if edge[1] != -1})
    assert sum(v[1] for v in trial["funded"].values()) == sum(
        n for (u, v), n in issued.items() if v == -1
    )
    return result, ports


def read_source(columns, witness_ids, turns):
    # Calibrate only on the independent single-donor purchases. Each column is
    # the measured number of turns per unit funding at its named donor.
    effective = solve(
        [[columns[k][i] for k in (1, 2, 3)] for i in witness_ids],
        [turns[i] for i in witness_ids],
    )
    delta = columns[0][0] - sum(col[0] for col in columns[1:]) / 3
    central = (
        turns[0]
        - sum(w * col[0] for w, col in zip(effective, columns[1:], strict=True))
    ) / delta
    return effective, [central, *(w - central / 3 for w in effective)]


def main():
    forecasts = json.loads((HERE / "forecast.json").read_text())
    held = json.loads(gzip.decompress((HERE / "held.json.gz").read_bytes()))
    assert set(held) == {f"{p}/{s}" for p in forecasts for s in (1477, 2026)}
    for key, panel in held.items():
        spec = forecasts[key.rsplit("/", 1)[0]]
        sites, q = spec["sites"], spec["period"]
        warm = panel["warm"]
        assert warm["funded"] == {str(u): [0, 1] for u in sites}
        _, last = tickets(
            spec, panel["inlets"], warm, [0] * len(sites), [-1] * len(sites)
        )
        assert min(last) >= 0
        downstream = {
            u: doors[d] for u, doors, d in zip(sites, spec["doors"], last, strict=True)
        }
        for u in sites:
            seen = set()
            while u != -1:
                assert u not in seen
                seen.add(u)
                u = downstream[u]
        cuts = [len(bytes.fromhex(t)) for t in warm["books"]]
        assert set(panel["runs"]) == spec["runs"].keys() | {"one"}
        readings = {}
        for name, run in panel["runs"].items():
            counts, final = tickets(spec, panel["inlets"], run, cuts, last)
            if name == "one":
                assert list(run["funded"].values()) == [[cuts[0], 1]]
                assert any(len(set(n)) > 1 for n in counts)
                continue
            pred = spec["runs"][name]
            assert counts == [[n] * 3 for n in pred["turns"]] and final == last
            readings[name] = [t[0] for t in counts]
        columns = [[Fraction(n, q) for n in readings[f"meter{k}"]] for k in range(4)]
        for i, j in combinations(range(4), 2):
            assert columns[i][j] == columns[j][i]
        ranges = [
            columns[i][i] + columns[j][j] - 2 * columns[i][j]
            for i, j in combinations(range(4), 2)
        ]
        witnesses = [sites.index(u) for u in spec["witnesses"]]
        for name, turns in readings.items():
            effective, recovered = read_source(columns, witnesses, turns)
            # Reveal donor books only after reconstructing the load.
            paid = [
                panel["runs"][name]["funded"].get(str(u), [0, 0])[1] for u in sites[:4]
            ]
            assert recovered == paid == spec["runs"][name]["dose"]
            if name in ("central", "surround"):
                assert effective == [q] * 3
        a, b = (panel["runs"][n]["books"] for n in ("central", "surround"))
        equal_order = 0
        for t, v in zip(a[4:], b[4:], strict=True):
            assert Counter(bytes.fromhex(t)) == Counter(bytes.fromhex(v))
            equal_order += t == v
        assert readings["central"][0] - readings["surround"][0] == q
        assert readings["central"][1:] == readings["surround"][1:]
        print(
            key,
            "centre",
            readings["central"][0],
            readings["surround"][0],
            "witnesses",
            [readings["central"][i] for i in witnesses],
            "same outer order",
            equal_order,
            "/",
            len(sites) - 4,
            "squared ranges",
            ",".join(map(str, ranges)),
        )
    print("96 held whole-turn forecasts and 12 single-grant controls verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
