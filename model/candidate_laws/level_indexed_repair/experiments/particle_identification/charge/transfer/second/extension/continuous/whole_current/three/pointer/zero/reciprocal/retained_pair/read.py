"""Verify individual retained payments and predict the independent two-probe response."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
g = run_path(str(HERE.parent / "guard.py"))
cold = g["cold"]
letters = "CWMJKLRT"
leaf = {"W": 32674377, "R": 33360993}


def flights(books, order, doors, working, inputs):
    """Consume local tickets in a one-surplus serial trial, yielding each real catcher."""
    pages = {int(u): bytes.fromhex(s) for u, s in books.items()}
    pos = dict.fromkeys(pages, 0)
    for i in inputs:
        while i in working:
            k = pages[i][pos[i]]
            assert k == doors[i]
            pos[i] += 1
            doors[i] = (k + 1) % 3
            v = cold["chart"](i)[k]
            r = pages[v][pos[v]]
            assert 3 <= r <= 5 and order[v][r - 3] == i
            pos[v] += 1
            i = v
        yield i
    assert all(pos[u] == len(s) for u, s in pages.items())


def predict(ref, old, retained):
    # H t = s + sum_a e_a t(a)/3, from three exits at each new paid leaf.
    # old contains the independently metered vacant reference on this electrode.
    if not retained:
        return old.copy()
    a = retained[0]
    diagonal = 3 - ref[a][a]
    if len(retained) == 1:
        gain = {a: old[a] / diagonal}
    else:
        a, b = retained
        other = 3 - ref[b][b]
        cross = ref[a][b]
        assert cross == ref[b][a] and cross > 0
        det = diagonal * other - cross * cross
        assert det > 0
        gain = {
            a: (other * old[a] + cross * old[b]) / det,
            b: (diagonal * old[b] + cross * old[a]) / det,
        }
    return {k: old[k] + sum(ref[j][k] * h for j, h in gain.items()) for k in letters}


def main():
    archive = g["archive"](HERE / "books.json.gz")
    case = g["archive"](HERE.parent / "books.json.gz")["eight"]
    guard = g["archive"](HERE.parent / "guard.json.gz")["eight"]
    nodes = case["sites"]
    assert archive["sites"] == nodes | {"A": leaf["R"], "E": leaf["W"]}
    order = {int(k): v for k, v in archive["priority"].items()}
    start = {int(k): v for k, v in case["doors"].items()}
    working = set(nodes.values())
    ready = cold["decode"](case, case["setup"], start, commissioning=True)
    ref = {
        key: cold["decode"](case, shot, ready)
        for key, shot in (
            ("R", guard["R"]),
            ("W", case["shots"]["W"]),
            ("T", case["shots"]["T"]),
            ("LR", case["shots"]["LR"]),
        )
    }
    ref["L"] = g["subtract"](ref["LR"], ref["R"])
    assert (
        set(archive["sources"]) == {"B", "U", "D", "local"}
        and archive["sources"]["local"] == {}
    )
    for label in "BUD":
        s = case["shots"][label]
        doors = ready.copy()
        input_sites = [nodes[k] for k in s["recipe"]] * s["repetitions"]
        catches = list(flights(s["books"], order, doors, working, input_sites))
        assert doors == ready
        for k, u in leaf.items():
            last = max(j for j, v in enumerate(catches, 1) if v == u)
            credit = catches.count(u) + len(
                bytes.fromhex(case["setup"]["books"][str(u)])
            )
            assert archive["sources"][label][k] == [last, credit]
            assert all(v != u for v in catches[last:])
    assert set(archive["branches"]) == {"none", "W", "R", "WR", "replacement"}
    assert archive["branches"]["replacement"] == archive["branches"]["WR"]
    results = {}
    for label, arm in archive["branches"].items():
        kept = {"none": "", "replacement": "WR"}.get(label, label)
        workers = working | {leaf[k] for k in kept}
        original = ready | dict.fromkeys(leaf.values(), 0)
        for k, row in arm["prices"].items():
            assert row["price"] == (1 if k in kept else 2)
            assert (
                len(
                    list(
                        flights(
                            row["books"],
                            order,
                            original.copy(),
                            workers | {leaf[k]},
                            [leaf[k]],
                        )
                    )
                )
                == 1
            )
        for probe, row in arm["probes"].items():
            doors = original.copy()
            assert row["start"] == 0
            assert (
                len(list(flights(row["first"], order, doors, workers, [nodes[probe]])))
                == 1
            )
            # The shared cycle auditor checks every arrival, first return at the
            # recipe boundary, and equality of all three paid port totals.
            sites = nodes | {
                k: archive["sites"][k]
                for k, side in (("A", "R"), ("E", "W"))
                if side in kept
            }
            pockets = {v for u in workers for v in cold["chart"](u)} - workers
            local = workers | pockets
            assert all(not s for u, s in row["books"].items() if int(u) not in local)
            data = {
                "books": {k: v for k, v in row["books"].items() if int(k) in local},
                "recipe": probe,
                "repetitions": row["stop"],
            }
            framing = {
                "sites": sites,
                "priority": {u: v for u, v in order.items() if u in local},
            }
            obs = cold["decode"](framing, data, {u: original[u] for u in workers})
            expected = predict(ref, ref[probe], kept)
            assert all(obs[k] == expected[k] for k in letters)
            results[label, probe] = obs
    for k in archive["branches"]:
        assert results[k, "L"]["T"] == results[k, "T"]["L"]
    mix = {k: results[k, "L"]["T"] for k in archive["branches"]}
    connected = mix["WR"] - mix["W"] - mix["R"] + mix["none"]
    assert connected > 0
    print("Captured W/R, source grant and local credit:", archive["sources"])
    print("L input, T count per port:", {k: str(v) for k, v in mix.items()})
    print("Measured excess over the two single-capture shifts:", connected)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
