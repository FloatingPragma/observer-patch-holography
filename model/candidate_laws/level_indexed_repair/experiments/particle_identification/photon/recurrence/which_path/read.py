"""Decode every bilateral ticket and test what the independent late probe knows."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parent / "read.py"))
SOURCE, GATE, START = 1357, 1765, 1788
RING = (1357, 1714, 1719, 1712, 1353, 1358, 1357)
GUIDES = {
    1716: [GATE, START, 1791, 1784, 1763, 1716],
    1725: [GATE, START, 1791, 1784, 1773, 1706, 1723, 1726, 1725],
}
HOSTS = {1716: 1719, 1725: 1714}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def signed(path):
    edges = Counter()
    for u, v in zip(path, path[1:]):
        edges[min(u, v), max(u, v)] += 1 if u < v else -1
    return edges


def bilateral(paths):
    entries = defaultdict(list)
    for path in paths:
        for u, v in zip(path, path[1:]):
            entries[u].append(("out", v))
            entries[v].append(("in", u))
    return dict(entries)


def main():
    original = load(HERE.parent / "books.json.gz")
    held = load(HERE.parent / "held.json.gz")
    routes = []
    flux = []
    for side in (0, 1):
        arm = held[f"fourth/{side}/0/0"]
        route = reader["follow"](reader["events"](original, arm), SOURCE)
        assert route.count(1712) == 4 and route[-4:] == [1712, 1761, 1766, GATE]
        routes.append(route)
        flux.append(signed(route))
    difference = flux[0].copy()
    difference.subtract(flux[1])
    assert {edge: n for edge, n in difference.items() if n} == dict(signed(RING))
    for side, current in enumerate(flux):
        oriented = [
            current[min(u, v), max(u, v)] * (1 if u < v else -1)
            for u, v in zip(RING, RING[1:])
        ]
        assert sum(oriented) == (3, -3)[side]
        assert all(
            n == 0 for edge, n in current.items() if any(u in GUIDES for u in edge)
        )

    outcomes = {}
    for name, count in (("books.json.gz", 28), ("offring.json.gz", 8)):
        packet = load(HERE / name)
        assert len(packet["shots"]) == count
        for key, arm in packet["shots"].items():
            s, r, mode, clock = key.split("/")
            side, relay = int(s), int(r)
            guide, host, route = GUIDES[relay], HOSTS[relay], routes[side]
            assert set(guide[1:-1]).isdisjoint(route)
            rows = reader["events"](packet, arm)
            op, reply = rows[relay][-1]
            assert op == "out"
            doors = packet["ports"][str(relay)][0]
            alternative = next(u for u in doors if u not in (host, guide[-2]))
            # Separately forecast the probe answer, then check every local entry.
            advances = mode in ("offring", "local") or (
                mode in ("live", "replacement") and side == 0
            )
            assert reply == (alternative if advances else host)
            assert rows[relay][-2] == ("in", guide[-2])
            assert rows[relay].count(("in", guide[-2])) == 1
            assert (guide[-2], relay) not in zip(route, route[1:])
            assert rows[1784][-1] == ("out", guide[4])
            paths = []
            if mode in ("live", "replacement"):
                paths.append(route)
                assert arm["reports"] == ([4] if clock == "1" else [])
            else:
                assert arm["reports"] == []
            if mode == "local":
                hports = packet["ports"][str(host)][0]
                trap = hports[(hports.index(relay) + 1) % 3]
                primer = [host, relay, host, trap]
                local_current = signed(primer)
                assert all(n == 0 for edge, n in local_current.items() if relay in edge)
                paths.append(primer)
            if mode == "offring":
                primer = [alternative, relay, host]
                assert not (signed(primer).keys() & signed(RING).keys())
                paths.append(primer)
            paths.append((guide if mode == "live" else guide[1:]) + [reply])
            assert rows == bilateral(paths)
            if mode == "replacement":
                assert rows[GATE] == [("in", 1766)]
            if clock == "0":
                outcomes[side, relay, mode] = reply
    for relay in GUIDES:
        for mode in ("live", "replacement"):
            assert outcomes[0, relay, mode] != outcomes[1, relay, mode]
        for side in (0, 1):
            assert outcomes[side, relay, "replacement"] == outcomes[side, relay, "live"]
            assert (
                outcomes[side, relay, "local"]
                == outcomes[side, relay, "offring"]
                == outcomes[0, relay, "live"]
            )
            assert (
                outcomes[side, relay, "local-dark"]
                == outcomes[side, relay, "offring-dark"]
                == outcomes[1, relay, "live"]
            )
            assert outcomes[side, relay, "blank"] == outcomes[1, relay, "live"]
    print("Exactly one oriented circuit separates the two net-current maps.")
    print("Both off-circuit probes read the source with the original still captured.")
    print(
        "An independent primer with zero payments on the circuit reproduces each contrast."
    )


if __name__ == "__main__":
    main()
