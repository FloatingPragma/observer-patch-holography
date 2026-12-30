"""Follow each new grant using the participating observers' signed journals."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
tickets = run_path(str(HERE / "read.py"))["tickets"]


def route(spec, inlets, pulse, buyer):
    sites = spec["sites"]
    tapes = {
        u: deque(bytes.fromhex(t)) for u, t in zip(sites, pulse["books"], strict=True)
    }
    path, u = [], buyer
    while u != -1:
        door = tapes[u].popleft()
        assert door < 3
        v = spec["doors"][sites.index(u)][door]
        path.append((u, door, v))
        if v != -1:
            op = tapes[v].popleft()
            assert 3 <= op < 6 and inlets[sites.index(v)][op - 3] == u
        u = v
    assert not any(tapes.values())
    return path


def main():
    plan = json.loads((HERE / "forecast.json").read_text())
    held, follow = [
        json.loads(gzip.decompress((HERE / name).read_bytes()))
        for name in ("held.json.gz", "pulses.json.gz")
    ]
    assert held.keys() == follow.keys()
    probes = changes = 0
    for key, arms in follow.items():
        panel = held[key]
        spec = plan[key.rsplit("/", 1)[0]]
        sites, inlets = spec["sites"], panel["inlets"]
        warm = panel["warm"]
        cuts = [len(bytes.fromhex(b)) for b in warm["books"]]
        _, last = tickets(spec, inlets, warm, [0] * len(sites), [-1] * len(sites))
        paths = {}
        assert arms.keys() == {"blank", "central", "surround", "midpoint", "one"}
        for name, arm in arms.items():
            source = arm["source"]
            counts, end = tickets(spec, inlets, source, cuts, last)
            if name != "midpoint":
                assert source == panel["runs"][name]
            else:
                half = spec["period"] // 2
                expected = spec["runs"]["central"]["turns"].copy()
                expected[0] -= half
                assert counts == [[n] * 3 for n in expected] and end == last
                assert [source["funded"][str(s)][1] for s in sites[:4]] == [
                    3 * (spec["period"] - half),
                    half,
                    half,
                    half,
                ]
            begin = [
                cut + len(bytes.fromhex(t))
                for cut, t in zip(cuts, source["books"], strict=True)
            ]
            paths[name] = {}
            labs = sites[:4] + spec["witnesses"]
            assert set(arm["pulses"]) == set(map(str, labs))
            for lab in labs:
                pulse = arm["pulses"][str(lab)]
                assert pulse["funded"] == {str(lab): [begin[sites.index(lab)], 1]}
                tickets(spec, inlets, pulse, begin, end)
                paths[name][lab] = route(spec, inlets, pulse, lab)
                if name in ("central", "surround", "midpoint"):
                    assert pulse["books"] == arms["blank"]["pulses"][str(lab)]["books"]
        assert all(
            paths[name] == paths["blank"]
            for name in ("central", "surround", "midpoint")
        )
        changed = sum(p != paths["one"][u] for u, p in paths["blank"].items())
        changes += changed
        probes += len(paths["blank"])
        print(key, "fractional purchase changed", changed, "of", len(paths["blank"]))
    print(
        probes,
        "matched releases in each arm;",
        changes,
        "changed routes on the one-grant control.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
