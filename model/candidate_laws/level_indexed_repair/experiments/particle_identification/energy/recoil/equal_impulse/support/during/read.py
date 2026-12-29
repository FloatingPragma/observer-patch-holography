"""Score opposite return/work readings and reconstruct all source assignments."""

from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FOLLOW = run_path(str(HERE.parents[2] / "read.py"))["follow"]


def load(name):
    with gzip.open(name, "rt") as f:
        return json.load(f)


def ancestry(events):
    paid = {e[1]: node for node, e in events.items() if e[0] == "pay"}
    parents = {}
    for (u, j), event in events.items():
        p = [] if j == 1 else [(u, j - 1)]
        if event[0] == "receive":
            p.append(paid[event[1]])
        parents[u, j] = p
    past = {}
    for node in TopologicalSorter(parents).static_order():
        past[node] = set(parents[node]).union(*(past[n] for n in parents[node]))
    return past


def main():
    data = load(HERE / "books.json.gz")
    loaded = load(HERE / "load.json.gz")
    old = load(HERE.parents[1] / "books.json.gz")
    atlas = {int(k): v for k, v in data["ports"].items()}
    near = {int(k): v for source in (data, loaded) for k, v in source["near"].items()}
    priority = {
        int(k): v for source in (data, loaded) for k, v in source["priority"].items()
    }

    def ticket(w):
        u, v, side, slot, issue, credit = w
        assert near[u][side] == v and priority[v][slot - 3] == u
        assert 0 <= side < 3 <= slot < 6 and issue > 0 and credit > 0
        return u, v

    def meter(panel, r, x):
        off, base = panel["0"]
        pulse, on = panel["1"]
        assert off is None and ticket(pulse) == (x, r) and len(on) == len(base) + 1
        assert [(ticket(w), w[4]) for w in on[:-1]] == [(ticket(w), w[4]) for w in base]
        assert ticket(on[-1])[0] == r
        return len(base), on[-1][1]

    ring = data["ring"]
    for i in (2, 4):
        fork = ring[i]
        r = ring[(i + 1) % 6]
        forward = ring[(i + 2) % 6]
        (x,) = set(near[r]) - {forward, fork}
        for size in (1, 2):
            paths = {}
            livepaths = {}
            original_end = {}
            for mode in ("hit", "preturn", "shadow"):
                key = f"{i}/{size}/{mode}"
                case = data["rows"][key]
                real = mode == "hit"
                turned = mode == "shadow"
                expect = dict(
                    pre=(0, forward),
                    in1=(0, forward),
                    out1=(0, forward),
                    post=(0, forward),
                )
                if real:
                    expect.update(out1=(1, x), in2=(0, x), out2=(0, x), post=(0, x))
                elif turned:
                    expect = dict.fromkeys(expect, (0, x))
                actual = {
                    gate: meter(row, r, x) for gate, row in case["panels"].items()
                }
                assert actual == expect
                science = case["science"]
                if real:
                    assert (
                        science["pages"]
                        == old["trials"][f"{2**size - 1}/{i}/0"]["pages"]
                    )
                (regular,), amb, *_ = FOLLOW(science, near, priority)
                assert not amb
                paths[mode] = regular[1]
                live = case["live"]
                arm = live["result"]
                assert ticket(live["probe"]) == (x, r)
                cut = live["cut"]
                last = bytes.fromhex(cut[str(fork)])[-1]
                assert priority[fork][last - 3] == ring[i - 1]
                assert str(x) not in cut and str(atlas[i]["trap"]) not in cut
                assert all(arm["pages"][u].startswith(v) for u, v in cut.items())
                (one,), amb, _, events = FOLLOW(arm, near, priority)
                assert not amb and one[1][:-1] == regular[1]
                assert one[1][0][-1] == atlas[i]["trap"]
                probe = one[1][-1]
                assert probe[:3] == ((x, r, x) if real or turned else (x, r, forward))
                if real or turned:
                    target_site = atlas[i]["trap"]
                    (target_receipt,) = (
                        k
                        for k, e in events.items()
                        if k[0] == target_site and e[0] == "receive"
                    )
                    (returned,) = (
                        k
                        for k, e in events.items()
                        if k[0] == x and e[0] == "receive" and e[1][0] == r
                    )
                    past = ancestry(events)
                    assert (
                        target_receipt not in past[returned]
                        and returned not in past[target_receipt]
                    )
                livepaths[mode] = one[1]
                original_end[mode] = arm["occupiedTraps"]
            assert paths["hit"][:size] == paths["preturn"] == paths["shadow"]
            control = loaded["rows"][f"{i}/{size}/preturn"]
            assert control["science"] == data["rows"][f"{i}/{size}/preturn"]["science"]
            assert control["panels"] == data["rows"][f"{i}/{size}/preturn"]["panels"]
            arm = control["live"]["result"]
            cal = control["live"]["calibration"]
            assert ticket(cal["ticket"]) == (r, forward) and meter(
                cal["after"], r, x
            ) == (0, x)
            (one,), amb, *_ = FOLLOW(arm, near, priority)
            assert not amb
            old_routes = livepaths["hit"]
            actual = one[1]
            assert actual[:size] == old_routes[:size] and actual[-1] == old_routes[-1]
            driver = old_routes[size]
            assert actual[size] == driver[driver.index(r) :]
            assert arm["occupiedTraps"] == original_end["hit"]
            print(
                f"Inlet {i}, load {size}: {x} pushes {r}. Forward {forward}, "
                f"collision return {x}. Independently financed support reproduces "
                f"the full probe and driver suffix; 2027 always reaches {actual[0][-1]}."
            )


if __name__ == "__main__":
    assert __debug__
    main()
