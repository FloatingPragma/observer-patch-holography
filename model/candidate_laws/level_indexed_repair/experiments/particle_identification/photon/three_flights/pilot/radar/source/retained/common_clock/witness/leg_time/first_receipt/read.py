"""Check first deliveries and the complete intervening chain without the simulator."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
relay = run_path(str(HERE.parent / "relay.py"))
m = relay["m"]
far = m["FAR"]
load = m["load"]


def length_bounds(squares):
    lo = hi = Q(0)
    for q in squares:
        a, b = m["root"](q)
        assert 0 <= a < b and a * a <= q < b * b
        lo += a
        hi += b
    return lo, hi


def guides():
    data = load(HERE / "labels.json.gz")
    controls = load(HERE.parent / "service.json.gz")
    phase = load(HERE.parents[1] / "phase.json.gz")
    assert len(data) == 16 and data.keys() == controls.keys()
    purchases = {
        f"{sense}/{key}": bids
        for sense, source in (
            (1, m["TRAIN"] / "echo/aperture/common.json.gz"),
            (-1, HERE.parent / "held.json.gz"),
        )
        for key, bids in load(source).items()
    }
    assert purchases.keys() == data.keys()
    routes = {}
    count = 0
    for key, row in data.items():
        bare = phase[key]["bare"]
        path = relay["L"]["R"]["free_path"](bare, 1950)
        assert (
            len(set(path)) == len(path) - 1
            and path[:2] == [1950, 1947]
            and path[-1] == 1950
        )
        normal = controls[key]["normal"]["2/0"]
        assert row["0"] == normal
        marks = relay["measure"](normal, path, bare, "normal")
        launch, ticks = marks[1950]
        assert launch == 2 and len(path) - 1 == 2 * ticks
        bids = purchases[key]
        assert set(map(int, bids)) == set(path)
        intervals = 0
        if key == "1/4/2/189":
            assert marks[1950] == (2, 24)
        quiet, _ = relay["L"]["signed"](row["quiet"], False)
        assert all(not tag for book in quiet.values() for _, _, tag in book)
        for u in path[:-1]:
            assert len(quiet[u]) == 36 and all(
                s == "in" and not z for s, _, z in quiet[u]
            )
        for ink in range(4):
            raw = row[str(ink)]
            assert far["strip"](raw) == normal
            log, matched = relay["L"]["signed"](raw, False)
            # Verify all pilot issues against the suppressed-launch control.
            for u in log.keys() - set(path):
                assert log[u] == quiet[u]
            for i, (u, v) in enumerate(zip(path, path[1:])):
                (j,) = [n for n, (s, w, z) in enumerate(log[v]) if s == "in" and w == u]
                a, b = matched[v, j]
                assert a == u and log[u][b] == ("out", v, ink if i else ink & 1)
                received = log[v][j][2]
                prior = {1950: ink & 1, 1947: ink & 2}.get(v, 0)
                for _, _, bits in log[v][:j]:
                    prior |= bits
                if ink == 3:
                    bit = 2 if i else 1
                    assert received & ~prior & bit
                    if v != 1950:
                        peer, carried = next(
                            (w, z) for side, w, z in log[v][j + 1 :] if side == "out"
                        )
                        assert peer == path[i + 2] and carried & bit
                        intervals += 1
                    count += 1
        assert intervals == 2 * ticks - 1
        routes[key] = (ticks, intervals, *length_bounds(m["squares"](bids, path)))
    assert count == 688 and sum(row[1] for row in routes.values()) == 672
    print("16 guides, 688 first deliveries, 672 intervals to the next issue")
    return routes


def train():
    cases = load(m["TRAIN"] / "on_ticket/survey.json.gz")
    rec = load(HERE.parent / "contacts.json.gz")
    F, R, P = far["F"], far["R"], far["P"]
    U, V, B = 62739, 62748, 62832
    # One-based local receipt and issue numbers. Zero cost on the two
    # intermediate returns. The final return from B is also left free.
    chain = [
        (F, 47, R, 46, 1),
        (R, 47, U, 45, 4),
        (U, 48, V, 48, 4),
        (V, 52, U, 49, 0),
        (U, 51, R, 51, 0),
        (R, 52, F, 53, 4),
        (F, 54, B, 54, 4),
        (B, 55, F, 56, 0),
    ]
    windows = []
    for win in (0, 1):
        prefix = f"{win}/2/three/"
        row = cases[prefix + "prompt"]
        far["blind"](row, "prompt")
        raw = row["cuts"]["zero"]
        assert far["strip"](raw) == cases[prefix + "plain"]["cuts"]["zero"]
        copy = rec[prefix + "period"]
        assert all(
            far["strip"](copy["books"]["zero"])[k] == x
            for k, x in far["strip"](raw).items()
        )
        chart = {int(u): v for u, v in copy["chart"].items()}
        assert all(chart[int(u)] == v for u, v in row["chart"].items())
        ds = far["WORK"]["table"](copy, tuple(map(int, row["chart"])), chart, -1, 96)
        events = far["decode"](row, raw)
        words = far["directions"](events)
        assert words[F][44] == words[F][56] == -P
        assert words[F][:45].count(-P) == 8 and words[F][:57].count(-P) == 10
        assert row["authored"] == [[F, 1, 45], [R, 4, 46], [F, 2, 57], [R, 8, 58]]
        squares = []
        waits = []
        last, n = F, 45
        for leg, (u, i, v, j, bit) in enumerate(chain):
            assert last == u and n < i
            dest, z = events[u][i - 1]
            assert dest == v and events[v][j - 1] == (-u, z)
            assert words[u][:i].count(v) == words[v][:j].count(-u)
            prior = 0
            for _, bits in events[v][: j - 1]:
                prior |= bits
            for author, bits, after in row["authored"]:
                if author == v and after < j:
                    prior |= bits
            fresh = z & ~prior
            if bit:
                assert fresh & bit
                squares.append(ds[u, v])
                k, peer, carried = next(
                    (k, w, bits)
                    for k, (w, bits) in enumerate(events[v][j:], j + 1)
                    if w > 0
                )
                sender, departure = chain[leg + 1][:2]
                assert sender == v and k <= departure and carried & bit
                waits.append((v, j, k, peer, departure))
            else:
                assert not fresh
            last, n = v, j
        assert (last, n) == (F, 56)
        assert waits == [
            (R, 46, 47, U, 47),
            (U, 45, 47, 63116, 48),
            (V, 48, 50, 62725, 52),
            (F, 53, 54, B, 54),
            (B, 54, 55, F, 55),
        ]
        lo, hi = length_bounds(squares)
        assert lo > Q(4084, 1000) and 2 / lo < Q(48965, 100000)
        print("window", win, "five deliveries, K >=", float(lo), "g <", float(2 / lo))
        windows.append((lo, hi))
    return windows


def compare(windows, routes):
    # With a common mean, gK + 5s < 2 gives gL + ms < 2 max(L/K, m/5).
    # At equal periods, the fraction of time outside gL exceeds 1 - 2L/[K(t-1)].
    for win, (klo, khi) in enumerate(windows):
        g, wait = Q(1, 200), Q(49, 100)
        assert g * khi + 4 * wait < 2
        shares = []
        for key, (ticks, intervals, lo, hi) in routes.items():
            lower = ticks - 1
            ceiling = 2 * max(hi / klo, Q(intervals, 5))
            assert ceiling < lower and 2 * hi < klo * lower
            factor = Q(5 * lower, 2 * intervals)
            share = 1 - 2 * hi / (klo * lower)
            assert factor >= Q(45, 37) and share > Q(1595, 10000)
            shares.append(share)
            if ticks == 24:
                assert factor == Q(115, 94)
            if key == "1/4/2/189":
                assert ceiling / lower < Q(83122, 100000) and share > Q(1687, 10000)
                assert hi < Q(39045, 1000) and lower / hi > Q(589, 1000)
                assert lower - 2 * hi / klo > Q(388, 100)
                print(key, "r <", float(ceiling / lower), "share >", float(share))
            # Strictly inside the guide's endpoint bounds with only four train waits.
            handling = intervals * wait
            assert lower < g * lo + handling <= g * hi + handling < ticks + 1
        print("window", win, "all 16 service shares above", float(min(shares)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare(train(), guides())
