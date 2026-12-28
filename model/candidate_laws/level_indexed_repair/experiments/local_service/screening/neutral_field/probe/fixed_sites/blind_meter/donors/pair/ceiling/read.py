"""Check the hidden first turn and compare every local paid probe ticket."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def blind(prior, probes):
    result = {}
    for name, p in prior.items():
        d, pr = p["doors"], p["priority"]
        arms = probes[name]
        sites = set(range(38))
        paths = {
            a: [parent["follow"](f, d, pr) for f in seq] for a, seq in arms.items()
        }
        first = {a: parent["reports"](seq, sites, True) for a, seq in arms.items()}
        assert all(set(h) == sites for h in first.values())
        assert first["A"] == first["B"] and arms["A"] == arms["B"]
        assert first["A"] != first["C"]
        prescan_labels = {}
        for flight in p["before"]:
            for u, tape in enumerate(flight):
                for word in bytes.fromhex(tape):
                    if word % 8 < 3:
                        prescan_labels[u] = word >> 3
        assert prescan_labels == dict.fromkeys(sites, 31)
        local = parent["decode"](
            d, [dict(before=p["before"], after=arms[a]) for a in "ABC"]
        )
        assert [v["parityWord"] for v in local] == [128, 128, 0]
        result[name] = dict(
            identicalProbeLengths=list(map(len, paths["A"])),
            readings=local,
            positiveControl=parent["distinguish"](paths["A"], paths["C"], d),
        )
    return result


def check_sources(prior, old_keys, hidden, probes, readings):
    for name, p in prior.items():
        d, pr = p["doors"], p["priority"]
        assert d[35] == [22, 38, 28]
        hands = old_keys[name]["preparedHands"].copy()

        def rows(tape, h):
            return parent["contacts"](tape, d, pr, h)

        def imbalance(tape, h):
            return [sum(r[:3]) - sum(r[3:]) for r in rows(tape, h)]

        assert imbalance(old_keys[name]["opening"], hands) == [3] * 38
        for probe in p["before"]:
            assert imbalance(probe, hands) == [int(u == 26) for u in range(38)]
        close = {}
        for arm, s in hidden[name].items():
            h = hands.copy()
            front = rows(s["front"], h)
            assert h == hands
            issued = [[sum(row[:3]), sum(row[3:])] for row in front]
            expected = {35: [3, 0], 22: [0, 1], 28: [0, 1]} if arm == "A" else {}
            assert {u: r for u, r in enumerate(issued) if r != [0, 0]} == expected
            if arm == "A":
                assert front[35][:3] == [1, 1, 1]
            g = {int(v): n for v, n in s["grants"].items()}
            assert g == {"A": {35: 3}, "B": {22: 1, 28: 1}, "C": {}}[arm]
            delta = imbalance(s["remainder"], h)
            assert all(
                delta[u] + sent - got == g.get(u, 0)
                for u, (sent, got) in enumerate(issued)
            )
            close[arm] = h.copy()
            for probe in probes[name][arm]:
                assert imbalance(probe, h) == [int(u == 26) for u in range(38)]
        assert close["A"] == close["B"]
        assert hidden[name]["A"]["remainder"] == hidden[name]["B"]["remainder"]
        assert set(close) == {"A", "B", "C"}
        # Each absent receiver slot is checked by contacts(), and every route
        # in blind() ends at the actual collector after one single grant.
        readings[name]["extraSourcePrefix"] = {
            str(u): hidden[name]["A"]["front"][u] for u in (22, 28, 35)
        }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    prior = load(HERE.parent / "books.json.gz")
    probes = load(HERE / "books.json.gz")
    readings = blind(prior, probes)
    check_sources(
        prior,
        load(HERE.parent / "sealed.json.gz"),
        load(HERE / "source.json.gz"),
        probes,
        readings,
    )
    raw = json.dumps(readings, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    for k, r in readings.items():
        print(k, r["identicalProbeLengths"], r["positiveControl"])
