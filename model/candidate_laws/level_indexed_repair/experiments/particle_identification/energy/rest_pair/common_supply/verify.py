"""Check two independent work records and a five-grant comparison of their units."""

from collections import Counter
from gzip import decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REST = HERE.parent
EXPERIMENTS = REST.parents[2]
CURRENT = EXPERIMENTS / "collective_current"
RIG = CURRENT / "phase_transport/half_rate/independent_time"
REGION = run_path(str(CURRENT / "two_remaining/gap_region.py"))
GRID = REGION["grid"]
# One single-collector boundary in each laboratory.
REST_SITE, RIG_SITE = 33358340, 64625


def doors(u):
    return tuple(GRID["door"](202, u, k)[0] for k in range(3))


def collecting(v):
    return GRID["drains"](202, v)


def patch(radius):
    # Reproduce mirror_run.window, including the two extra home addresses.
    homes = set(REGION["region"](32590, radius)) | {0, 3}
    sites = {2 * h + b for h in homes for b in (0, 1) if not collecting(2 * h + b)}
    graph = {u: doors(u) for u in sites}
    reached = {u for u, row in graph.items() if any(v not in sites for v in row)}
    queue = list(reached)
    for u in queue:
        for v in graph[u]:
            if v in sites:
                assert u in graph[v]
                if v not in reached:
                    reached.add(v)
                    queue.append(v)
    assert sites == reached
    assert set(doors(RIG_SITE)) - sites == {64528} and RIG_SITE in sites
    return graph


def compare_turns():
    # Give each of the two sites a resident first if needed. All other
    # holdings are common offsets. Only these turns are granted permission.
    assert doors(REST_SITE) == (32670723, 33358343, 33358365)
    assert doors(RIG_SITE) == (64528, 64630, 64584)
    assert not collecting(REST_SITE) and not collecting(RIG_SITE)
    assert {v for u in (REST_SITE, RIG_SITE) for v in doors(u) if collecting(v)} == {
        33358365,
        64528,
    }
    left = [REST_SITE] * 3 + [64630, 64584]
    right = [32670723, 33358343] + [RIG_SITE] * 3

    def pay(program, station, hands):
        counts = Counter([REST_SITE, RIG_SITE, *program])
        hand = dict(hands)
        loss = []
        for _ in range(3):
            assert counts[station] > 1
            counts[station] -= 1
            v = doors(station)[hand[station]]
            hand[station] = (hand[station] + 1) % 3
            if collecting(v):
                loss.append(v)
            else:
                counts[v] += 1
        return counts, hand, loss

    for a, b in product(range(3), repeat=2):
        hands = {REST_SITE: a, RIG_SITE: b}
        x, y, out = pay(left, REST_SITE, hands)
        z, t, other = pay(right, RIG_SITE, hands)
        assert x == z and y == t == hands
        assert out == [33358365] and other == [64528]
        assert x.total() + len(out) == z.total() + len(other) == 7
        # Retaining separate losses permits prices 1 and 2 respectively.
        weight = {
            v: q for u, q in ((REST_SITE, 1), (RIG_SITE, 2)) for v in (u, *doors(u))
        }

        def value(program):
            return sum(weight[v] for v in program)

        assert (value(left), value(right)) == (7, 8)
        assert value(left) == value(x.elements()) + value(out) - value(
            [REST_SITE, RIG_SITE]
        )
        assert value(right) == value(z.elements()) + value(other) - value(
            [REST_SITE, RIG_SITE]
        )
    print("9 pairs of hands. Pooled bills 5 and 5. Separate prices allow 7 and 8.")


def receipts():
    rest = run_path(str(REST / "reset.py"))
    data = rest["load"](REST / "reset.json.gz")
    rest["verify"](data)
    menus = []
    for panel in data:
        # Direct deposits use a single opening. Flights can start with
        # different guide hands but deliver the same respective rest cuts.
        local = panel["tests"]["local"]
        assert all(row["first"] == local[""]["first"] for row in local.values())
        for u, (out, _) in panel["roster"].items():
            assert tuple(out) == doors(int(u)) and not collecting(int(u))
        roster = {int(k): v for k, v in panel["roster"].items()}

        def wins(row, test):
            bid, close, _ = test
            return rest["job"](roster, rest["all_words"](row["probe"], bid), close)

        prices = {}
        for label, row in panel["tests"]["flight"].items():
            winning = next(i for i, test in enumerate(row["tests"]) if wins(row, test))
            # Probes, bid, clock, and restoration, starting at the rest cut.
            prices[label] = len(rest["PROBES"]) + winning + 1 + 2
        menus.append(prices)
    crossed = run_path(str(RIG / "crossed.py"))
    crossed["verify"]()
    trials = json.loads(decompress(crossed["FILE"].read_bytes()))
    for radius, size in ((28, 2436), (32, 3166)):
        graph = patch(radius)
        assert len(graph) == size
        chart, roles = crossed["M"]["layout"](202, 0)
        assert all(tuple(chart[u][0]) == graph[u] for u in roles)
        print("Reachable collector or exit", radius, len(graph))
    totals = Counter()
    control = set()
    for f, n, _, _, _, stages, _ in trials:
        # Each further stage is exactly one paid grant. This purchase is
        # available on radius 28. Price it separately from the flight.
        assert stages[-1][1] == [700, 700]
        rig_cost = len(stages) - 1
        for label, cost in menus[f].items():
            assert cost + rig_cost == 10 - len(label) - n
            totals[cost + rig_cost] += 1
            if len(label) + n == 2:
                control.add((n, cost + 2 * rig_cost))
    assert control == {(0, 11), (1, 10), (2, 9)}
    assert totals == {6: 8, 7: 24, 8: 32, 9: 24, 10: 8}
    print("Independent paired bills", dict(sorted(totals.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare_turns()
    receipts()
