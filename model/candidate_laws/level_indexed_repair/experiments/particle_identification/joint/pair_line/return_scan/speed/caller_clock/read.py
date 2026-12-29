"""Rebuild every response from bilateral local journals and compare the actual clocks."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
GEOM = run_path(str(HERE.parents[4] / "photon/charged_target/read.py"))
J, X, R = PARENT["J"], PARENT["X"], PARENT["REC"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def path_of(row, charts, start=R):
    """Each clearance has at most one live surplus and a known opening station."""
    words, loss = row
    books = {int(h): deque(bytes.fromhex(s)) for h, s in words.items()}
    u, lost = start, 0
    edges = []
    while books.get(u):
        sent = books[u].popleft()
        assert sent % 8 < 3
        v = charts[str(u)][0][sent % 8]
        if v is None:
            lost += 1
            break
        received = books[v].popleft()
        assert 3 <= received % 8 < 6 and sent >> 3 == received >> 3
        assert charts[str(v)][1][received % 8 - 3] == u
        edges.append((u, v, received >> 3))
        u = v
    assert not any(books.values()) and lost == loss
    return edges


def read_clocks(annotations, rooms):
    stats = {}
    for name, row in annotations.items():
        sense, arm, rev, source, ref = name.split("/")
        original = rooms[name]
        _, heard = PARENT["unpack"](original)
        arrivals = [u for _, u, v in heard if v == R]
        science = PARENT["P"][-2]
        reference = PARENT["C"][arm][-2]
        both = Counter(arrivals) == Counter((science, reference))
        assert both == row["qualified"]
        born, r_clock = row["start"]
        assert born == sum(v == J for _, _, v in heard)
        assert r_clock == len(arrivals)
        origin = r_clock
        last_r = r_clock
        at_j = []
        for n, stage in enumerate(row["stages"]):
            for k, (u, v, tag) in enumerate(path_of(stage, row["charts"]), 1):
                assert tag == (16 if both else 0)
                if u == R:
                    last_r = r_clock
                if v == R:
                    r_clock += 1
                if v == J:
                    at_j.append((n, k, u, born + 1, last_r))
        assert at_j
        n, k, payer, close, last_r = at_j[0]
        assert n == len(row["stages"]) - 1
        if both:
            position = arrivals.index(science) + 1
            j_open = bytes.fromhex(original["before_reference"][str(J)])
            assert sum(3 <= word % 8 < 6 for word in j_open) == born
            stats[name] = (origin, position, n, k, payer, close, last_r)
            assert (born, close) == ((0, 1) if source == "direct" else (1, 2))
        else:
            assert not any(
                b >> 3
                for words, _ in row["stages"]
                for raw in words.values()
                for b in bytes.fromhex(raw)
            )
    assert len(stats) in (6, 24)
    return stats


def check_door(doors, originals, width):
    forecast = []
    for arm in PARENT["C"]:

        def get(source, turn):
            return doors[f"{arm}/{source}/{turn}"]

        for source in ("direct", "return"):
            initial = get(source, 0)
            original = originals[f"1/{arm}/0/{source}/1"]
            assert initial["stages"] == original["stages"]
        reference = get("return", 0)
        for turn in (0, 1, 2):
            controlled = get("direct", turn)
            for stage in controlled["stages"]:
                path_of(stage, controlled["charts"])
            # The first new issue at X on this separate job carries X's own bit.
            words = controlled["work"]
            x_paid = next(b for b in bytes.fromhex(words[str(X)]) if b % 8 < 3)
            assert x_paid >> 3 & 8
            payee = PARENT["peers"](X)[x_paid % 8]
            order = controlled["charts"].get(str(payee))
            if not order:
                order = get("return", 0)["charts"].get(str(payee))
            if order is None:
                inbound = GEOM["inbound"](payee)
            else:
                inbound = order[1]
            assert any(
                b >> 3 & 8 and 3 <= b % 8 < 6 and inbound[b % 8 - 3] == X
                for b in bytes.fromhex(words[str(payee)])
            )
            forecast.append((arm, turn, payee, len(controlled["stages"]) - 1))
        same = [get("direct", t)["stages"] == reference["stages"] for t in (0, 1, 2)]
        assert same == [False, True, False]
        assert [x[-1] for x in forecast if x[0] == arm] == (
            [2, 5, 6] if width == 8 else [2, 2, 5]
        )
        assert len({x[2] for x in forecast if x[0] == arm}) == 3
    return forecast


def cut_edges(stages, charts):
    physical = GEOM["working"]
    result = []
    for words, losses in stages:
        missing = []
        for h, raw in words.items():
            for w in bytes.fromhex(raw):
                port = w % 8
                if port < 3 and charts[h][0][port] is None:
                    other = PARENT["peers"](int(h))[port]
                    missing.append((other, physical(other)))
        assert len(missing) == losses
        result.extend(missing)
    return result


def final_clocks(row):
    jc, rc = row["start"]
    branches = []
    for stage in row["stages"]:
        clock = []
        for i, (_, v, _) in enumerate(path_of(stage, row["charts"]), 1):
            if v == J:
                jc += 1
                clock.append((i, "J", jc))
            elif v == R:
                rc += 1
                clock.append((i, "R", rc))
        branches.append(clock)
    return branches


def main():
    rooms = load(HERE.parent / "books.json.gz")
    panels, meter = {}, {}
    for width in (8, 9, 12, 18):
        panel = load(HERE / f"collar-{width}.json.gz")
        if width < 12:
            assert panel.keys() == rooms.keys() and len(panel) == 36
        else:
            assert set(panel) == {
                k for k in rooms if k.startswith("1/") and k.split("/")[2] == "0"
            }
        stats = read_clocks(panel, rooms)
        panels[width], meter[width] = panel, stats
        boundaries = {
            cut
            for row in panel.values()
            for cut in cut_edges(row["stages"], row["charts"])
        }
        if width >= 12:
            assert boundaries == {(33358365, False)}
        else:
            assert any(working for home, working in boundaries)
        print(
            f"Width {width}: {len(panel)} cases. Lost destinations:", sorted(boundaries)
        )
        for name, summary in stats.items():
            source = name.split("/")[3]
            assert summary[2] == (2 if width >= 12 or source == "direct" else 5)
            assert summary[-1] >= 4
    assert meter[8] == meter[9]
    assert meter[12] == meter[18]
    for name, small in panels[12].items():
        large = panels[18][name]
        assert small["stages"] == large["stages"]
        for first, second in zip(small["stages"], large["stages"], strict=True):
            assert path_of(first, small["charts"]) == path_of(second, large["charts"])
    for width in (8, 12):
        print(
            "Idle door controls",
            width,
            check_door(load(HERE / f"door-{width}.json.gz"), panels[width], width),
        )
    for arm in PARENT["C"]:
        prefix = f"1/{arm}/0/"
        direct = final_clocks(panels[12][prefix + "direct/1"])
        reflected = final_clocks(panels[12][prefix + "return/1"])
        extra = 6 if arm == "long" else 0
        assert direct == [
            [],
            [(2, "R", 3)],
            [
                (2, "R", 4),
                (6, "J", 1),
                (32, "J", 2),
                (36, "J", 3),
                (48 + extra, "R", 5),
                (94 + extra, "R", 6),
            ],
        ]
        assert reflected == [[], [(2, "R", 3)], [(2, "R", 4), (30, "J", 2)]]
    assert meter[12]["1/short/0/return/1"][1] == meter[12]["1/short/0/direct/1"][1] == 2
    print(
        "Short race: reflected J1→R1…R4→J2, direct R4→J1…J3→R5. Relative mean tick periods differ at least sixfold."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
