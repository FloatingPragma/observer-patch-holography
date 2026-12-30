"""Audit the work bill separately from the receiver predictions."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
N, K, B, X = R["N"], R["K"], R["B"], 32674332
STOP = 33358365
PRICE = HERE.parents[1] / "energy/rest_pair/outlet_calibration"
OLD = PRICE / "reciprocal_bonds/extended_pickup/clock/free_return/books.json.gz"


def credit_from_n(chart, books, u):
    return bytes.fromhex(books[str(u)]).count(3 + chart[u][1].index(N))


def predict(chart, books):
    """No N tape, exterior books, preparation or last-site information."""
    first = credit_from_n(chart, books, K)
    total = first + sum(credit_from_n(chart, books, u) for u in (B, X))
    return first-1, total-1


def layers(chart):
    distance = {N: 0}
    for r in range(1, 11):
        for u in list(distance):
            if distance[u] == r-1:
                for v in chart[u][0]:
                    distance.setdefault(v, r)
    assert distance[STOP] == 10
    for u, r in distance.items():
        if r < 10:
            assert len(set(chart[u][0])) == 3
            assert all(abs(distance[v]-r) == 1 and u in chart[v][0] for v in chart[u][0])
    return distance


def audit_setup(chart, trial, prior, occupied, inward, distance, *, bond=None):
    state = {int(h): list(row) for h, row in prior["residents"].items()}
    pages = defaultdict(bytearray)
    parked = 0
    for name, info in trial["jobs"]:
        if name == "fill":
            assert info not in state
            state[info] = [1, None]
        else:
            assert name == "turn" and inward
            u, v, out, inc, _, _ = info
            assert u != N and v != STOP
            assert chart[u][0][out] == v and 3 <= inc < 6 and chart[v][1][inc-3] == u
            assert state[u][1] in (None, out)
            state[u][1] = (out+1) % 3
            pages[u].append(out)
            pages[v].append(inc)
            parked += 1
    assert {str(u): ops.hex() for u, ops in pages.items()} == trial["setup"]
    assert trial["sink"] == prior["sink"] + parked
    cuts = Counter(prior["cuts"])
    cuts.update({str(u): len(t) for u, t in pages.items()})
    assert dict(cuts) == trial["cuts"]
    assert set(state) == occupied == set(map(int, trial["residents"]))
    for u, (count, side) in state.items():
        stock, hand = trial["residents"][str(u)]
        assert count == stock and side in (None, hand)
        if inward and u != N and (bond is None or u in bond):
            peers = chart[u][0]
            ordering = [distance.get(v, 11) for v in peers[hand:]+peers[:hand]]
            if bond is None:
                assert ordering == sorted(ordering)
            elif u == K:
                assert peers[hand] == N
            else:
                # A two-ended layer can also contain sideways contacts.
                later = [depth >= distance[u] for depth in ordering]
                assert later == sorted(later)
    assert trial["residents"][str(N)][1] == chart[N][0].index(K)


def audit_turns(chart, distance, path, turns):
    # Each edge in a closed ball, once in each direction. No edge outside it.
    start = 0
    for j in range(1, turns+1):
        edges = {(u, v) for u, r in distance.items() if r <= j
                 for v in chart[u][0] if v != -1 and distance[v] <= j}
        end = start + len(edges)
        assert path[end] == N
        assert set(zip(path[start:end], path[start+1:end+1])) == edges
        start = end


def read(chart, row, active, inward, distance, d):
    words = row["books"]
    if not active:
        assert not words and row["sink"] == row["end_sink"]
        assert row["end"] == {u: 1 for u in row["residents"]}
        return []
    witnesses = {str(h): words.get(str(h), "") for h in (K, B, X)}
    turns, exact = predict(chart, witnesses)
    clocks = R["local_clocks"](chart, words)
    n = len(clocks[2][N])
    assert n == exact
    R["gaps"](clocks, N)
    path = R["follow"](chart, words, N)
    R["periods"](path[1:-1] if path[-1] == -1 else path[1:])
    for u, raw in words.items():
        ops = bytes.fromhex(raw)
        outputs = [z for z in ops if z < 3]
        if outputs:
            assert outputs[0] == row["residents"][u][1]
    end = {u: 1 for u in row["residents"]}
    if path[-1] != -1:
        assert str(path[-1]) not in end
        end[str(path[-1])] = 1
    assert row["end"] == end
    assert row["end_sink"] == row["sink"] + (path[-1] == -1)
    if inward:
        assert turns == n//3 == d-1
        assert all(credit_from_n(chart, witnesses, u) in (d-1, d) for u in (B, X))
        audit_turns(chart, distance, path, turns)
    return path


def audit(panel, original, limit):
    rows = panel["runs"]
    chart = {int(u): links for u, links in panel["chart"].items()}
    distance = layers(chart)
    slots = {u: [[-1 if v == STOP else v for v in out], inc]
             for u, (out, inc) in chart.items()}
    # The earlier collar truncated remote doors. Compare all original
    # residents and everyone who signed before release, including outsiders.
    for source in original["runs"].values():
        for h in source["residents"].keys() | source["cuts"].keys():
            assert slots[int(h)] == original["chart"][h]
    arms = {("blank", 0), ("local", 0), ("flight", 0), ("flight", N)}
    settings = [(10, "inward")] if limit else [
        (r, mode) for r in (7, 8, 9) for mode in ("original", "inward")]
    menu = {f"{arm}/{hold}/{r}/{mode}" for arm, hold in arms for r, mode in settings}
    vacancies = {u for u, r in distance.items() if r == 8} if limit else set()
    assert set(rows) == menu | {f"omit/{u}" for u in vacancies}
    ties = defaultdict(Counter)
    routes = {}
    for key, row in rows.items():
        if key in menu:
            arm, hold, radius, mode = key.split("/")
            radius, hold, hole = int(radius), int(hold), None
        else:
            arm, hold, radius, mode = "flight", 0, 10, "inward"
            hole = int(key.split("/")[1])
        inward = mode == "inward"
        occupied = {u for u, r in distance.items() if r <= radius and u not in (hole, STOP)}
        source = original["runs"][f"{arm}/{hold}/1"]
        audit_setup(chart, row, source, occupied, inward, distance)
        active = arm != "blank" and not hold
        d = 8 if hole else min(radius+1, 10)
        path = read(slots, row, active, inward, distance, d)
        routes[key] = path
        if not active:
            continue
        if hole:
            assert path[-1] == hole
            ties[row["books"][str(K)]][path.count(N)-1] += 1
        else:
            assert row["books"] == rows[f"flight/0/{radius}/{mode}"]["books"]
            if limit:
                assert path[-1] == -1 and len(path)-1 == 1314
                assert len(row["jobs"]) == 236 and row["sink"] == 92
            elif inward:
                assert (path.count(N)-1, len(path)-1) == (3*radius, {7: 644, 8: 933, 9: 1300}[radius])
            else:
                assert (path.count(N)-1, len(path)-1) == {7: (4, 86), 8: (7, 341), 9: (10, 698)}[radius]
    if limit:
        assert sum(ties.values(), Counter()) == {21: 11, 22: 8, 23: 5}
        assert Counter({22: 8, 23: 5}) in ties.values()
    return routes


def main():
    old = R["load"](OLD, "b7b09ce98c7d5ef7173ed5cda5cf52a6d9be223d9288f4e58347dd897e94ec3b")
    for name, digest in (
        ("shells", "3d5f884579cae56fc75bde86cc523745f79ff9d762ca9c5a6d59b11e86ed3d6c"),
        ("edge", "cff2f3179f302868bcdf9b24dbd27b422aabef6dcfdd74cf6d39ce6312c0e9b3"),
    ):
        data = R["load"](name+".json.gz", digest)
        assert set(data) == {"0", "1"}
        paths = [audit(data[p], old[f"3/{p}/0"], name == "edge") for p in ("0", "1")]
        assert paths[0] == paths[1]
    print("Nine complete turns. One final deposit at the native collector. All 24 vacancy tests agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
