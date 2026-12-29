"""Read both currents, challenge prices and free releases without native dependencies."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RET = runpy.run_path(str(HERE.parent / "read.py"))
BASE = RET["PRIOR"]
load, prices = BASE["load"], BASE["PRICES"]


def field_tickets(words, roster):
    issued, received, credits = Counter(), Counter(), Counter()
    for key, tape in words.items():
        u = int(key)
        for byte in bytes.fromhex(tape):
            assert byte < 6
            if byte < 3:
                issued[u, roster[key][0][byte]] += 1
            else:
                received[roster[key][1][byte - 3], u] += 1
                credits[u] += 1
    assert issued == received
    return issued, credits


def fresh_panel(panel, traffic, credits):
    """Use each local clock's actual field endpoint as its new origin."""
    new = {}
    for name, tasks in panel.items():
        u = int(name)
        new[name] = [
            [
                cost,
                k,
                ordinal - traffic[u, v],
                cu - credits[u],
                v,
                slot,
                cv - credits[v],
            ]
            for cost, k, ordinal, cu, v, slot, cv in tasks
        ]
    return new


def check():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    ring, rim = data["ring"], data["rim"]
    assert (ring, rim) == (old["ring"], old["rim"])
    sites = ring + rim
    weights = RET["effective_meter"](sites)
    paths = {
        "00": [[0, 1, 2, 1, 7], [3, 4, 5, 4, 10]],
        "++": [[0, 1, 7], [3, 4, 10]],
        "--": [[0, 1, 2, 3, 4, 5, 0, 6], [3, 4, 5, 0, 1, 2, 3, 9]],
        "+-": [[0, 1, 7], [3, 4, 5, 0, 1, 7]],
        "-+": [[0, 1, 2, 3, 4, 10], [3, 4, 10]],
    }
    assert len(data["groups"]) == 2
    for priority, group in enumerate(data["groups"]):
        roster, settings = group["roster"], group["settings"]
        assert len(settings) == 9
        for mode, tracks in paths.items():
            readings = []
            for kind in ("live",) if mode == "00" else ("live", "preset"):
                setting = settings[f"{mode}/{kind}"]
                expected, grants = Counter(), []
                for idx, sense in zip((1, 4), mode, strict=True):
                    b, t = ring[idx : idx + 2]
                    edge = (b, t) if sense == "+" else (t, b)
                    if sense == "0" or kind == "preset":
                        grants.extend((b, t))
                    else:
                        expected[edge] += 1
                        grants.extend((edge[0], edge[0]))
                assert setting["grants"] == grants
                traffic, credits = field_tickets(setting["field"], roster)
                assert expected == traffic
                field_current = sum(
                    1 if (ring.index(v) - ring.index(u)) % 6 == 1 else -1
                    for (u, v) in traffic.elements()
                )
                assert field_current == (
                    0 if kind == "preset" else mode.count("+") - mode.count("-")
                )
                cold = prices(setting["opening"], roster, Counter(), Counter())
                pre = prices(setting["pre"], roster, traffic, credits)
                assert set(pre) == set(cold) == set(sites)
                for u, (n, h) in cold.items():
                    assert n == int(u in (ring[0], ring[3]))
                    assert pre[u] == (
                        int(u in ring),
                        (h + sum(traffic[u, v] for v in sites)) % 3,
                    )
                if kind == "live":
                    assert setting["opening"] == settings["00/live"]["opening"]

                def fresh(panel):
                    return fresh_panel(panel, traffic, credits)

                shots = []
                for label in ("blank", "0", "3"):
                    raw = setting["cases"][label]
                    row = dict(
                        grants=raw["grants"],
                        cold=fresh(setting["pre"]),
                        admission=fresh(raw["admission"]),
                        cuts=[
                            dict(entries=cut["entries"], panel=fresh(cut["panel"]))
                            for cut in raw["cuts"]
                        ],
                    )
                    snapshots, _ = BASE["track"](row, roster, sites, weights)
                    shots.append(row)
                    if label == "blank":
                        assert row["grants"] == row["cuts"] == [] and snapshots == [
                            ({}, {})
                        ]
                        continue
                    i = int(label)
                    path = tracks[i // 3]
                    s = weights[i]
                    assert row["grants"] == [sites[i]]
                    contacts = RET["contacts"](row, roster)
                    assert [(a, b) for a, b, _ in contacts] == [
                        (sites[u], sites[v]) for u, v in zip(path, path[1:])
                    ]
                    assert all(
                        snap == ({sites[j]: s}, {sites[j]: 1})
                        for snap, j in zip(snapshots[:2], path)
                    )
                    if mode == "00":
                        assert snapshots == [
                            ({sites[j]: s}, {sites[j]: 1}) for j in path
                        ]
                        if priority == 0:
                            assert row == old["cases"][f"return/{i}"]
                    # Predict the whole new flight using only the paid doors before admission.
                    hand = {u: h for u, (_, h) in pre.items()}
                    for a, b, _ in contacts:
                        assert roster[str(a)][0][hand[a]] == b
                        hand[a] = (hand[a] + 1) % 3
                    terminal = sites[path[-1]]
                    savings = BASE["terminal_savings"](
                        row["cold"], row["cuts"][-1]["panel"], rim
                    )
                    assert savings == [
                        (1, 1, 1) if u == terminal else (0, 0, 0) for u in rim
                    ]
                    value = BASE["differential"](savings)
                    assert value == weights[path[-1]] == snapshots[-1][0][terminal]
                    displacement = sum(
                        1 if (b - a) % 6 == 1 else -1
                        for a, b in zip(path[:-1], path[1:-1])
                    )
                    if mode in ("++", "--"):
                        assert displacement == (1 if mode == "++" else 6)
                        assert value == (s if mode == "++" else 3 * s)
                        if mode == "++":
                            assert snapshots[-1][0] == {terminal: s}
                        else:
                            assert snapshots[3][0] == {
                                ring[(i + 2) % 6]: 2 * s,
                                ring[(i + 3) % 6]: -s,
                            }
                            assert (
                                sum(
                                    v
                                    for u, v in snapshots[-1][0].items()
                                    if u != terminal
                                )
                                == -2 * s
                            )
                    if kind == "live" and priority == 0:
                        print(
                            mode,
                            i,
                            "middle receipt",
                            credits[ring[i + 1]] + 1,
                            "ring displacement",
                            displacement,
                            "catcher",
                            terminal,
                            "signed saving",
                            value,
                        )
                readings.append(shots)
            if mode != "00":
                assert readings[0] == readings[1]


if __name__ == "__main__":
    check()
