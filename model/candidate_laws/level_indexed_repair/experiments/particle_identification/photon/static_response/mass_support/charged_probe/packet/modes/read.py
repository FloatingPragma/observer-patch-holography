"""Track two independently calibrated terminal-work contrasts on each paid packet flight."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PACKET = run_path(str(HERE.parent / "read.py"))
STATIC = PACKET["OLD"]["STATIC"]
RING = run_path(str(STATIC / "read.py"))
PROFILES = run_path(str(STATIC / "mass_support/mixed_response/read.py"))["SINES"]
load, panel = PACKET["load"], PACKET["panel"]


def calibration(archive, paths, profile):
    sites, chart = archive["sites"], archive["chart"]
    terminal = {sites[12 + k]: profile[k // 2] for k in range(12)}
    gain = dict(terminal)
    for j, u in enumerate(sites[:6]):
        shots = paths[f"far/{j}"]
        gain[u] = F(sum(terminal[sites[path[-1]]] for path in shots), len(shots))
    # At each forwarding station, complete turns pay the two terminal
    # catchers and the ring once apiece. The two terminal gains agree.
    for j, u in enumerate(sites[6:12]):
        gain[u] = (gain[sites[j]] + 2 * profile[j]) / 3
    offset = {}
    for u in sites[:12]:
        values = [0]
        for v in chart[str(u)][0]:
            values.append(values[-1] + gain[u] - gain[v])
        assert values.pop() == 0
        offset[u] = values
    return gain, offset


def readings(view, quiet, gain, offset):
    stock, hands = view
    base, earlier = quiet
    work = {u: stock[u] - base[u] for u in stock if stock[u] != base[u]}
    signed = {}
    for u in stock:
        turns = offset.get(u, (0, 0, 0))
        value = gain[u] * (stock[u] - base[u]) + turns[hands[u]] - turns[earlier[u]]
        if value:
            signed[u] = value
    return work, signed


def track(row, quiet, chart, gain, offset, source):
    flight = row["science"]
    route = PACKET["route"](flight["complete"], source, chart)
    assert len(route) == len(flight["cuts"])
    trail = []
    for index, cut in enumerate(flight["cuts"]):
        assert PACKET["route"](cut["book"], source, chart) == route[: index + 1]
        work, signed = readings(panel(cut["panel"], chart), quiet, gain, offset)
        assert work == {route[index]: 1}
        if index:
            u, v = route[index - 1 : index + 1]
            expected = Counter(trail[-1])
            expected[u] -= gain[v]
            expected[v] += gain[v]
            assert signed == {k: value for k, value in expected.items() if value}
        trail.append(signed)
    return route, trail


def impact(row, quiet, chart, gain, offset, x, y, rim):
    records = {}
    for label, arm in row["impact"]["arms"].items():
        stock, hands = panel(arm["price"], chart)
        # A first-task bid saturates at two residents. Independent successive
        # task purchases count every payable unit, followed by a refusal.
        bids = arm["work"]
        assert [b[0] for b in bids] == [0] * (1 + int(label != "off")) + [8]
        stock[x] = len(bids)
        before = readings((stock, hands), quiet, gain, offset)[1]
        payer = {"ring": y, "rim": rim}.get(label)
        if payer is not None:
            assert PACKET["payment"](arm["incident"], chart)[:2] == (payer, x)
        else:
            assert not arm["incident"]
        destinations = [y] if label == "off" else [y, rim]
        assert [PACKET["payment"](b[1], chart)[:2] for b in bids[:-1]] == [
            (x, v) for v in destinations
        ]
        work, after = readings(panel(arm["after"], chart), quiet, gain, offset)
        assert work == {v: 1 for v in destinations}
        expected = Counter(before)
        for v in destinations:
            expected[x] -= gain[v]
            expected[v] += gain[v]
        assert after == {k: value for k, value in expected.items() if value}
        records[label] = (before, after)
    return records


def main():
    static = load(STATIC / "books.json.gz")
    paths, _, _ = RING["read_records"](static, RING["MOUNTS"])
    data = load(HERE.parent / "books.json.gz")
    rows, sites, chart = data["rows"], data["sites"], data["chart"]
    assert sites == static["sites"]
    assert all(chart[str(u)] == static["chart"][str(u)] for u in sites)
    summary = {}
    for index, (profile, unit) in enumerate(
        zip(PROFILES, (F(2, 5), F(2, 11)), strict=True)
    ):
        gain, offset = calibration(static, paths, profile)
        assert [gain[u] for u in sites[:6]] == [unit * w for w in profile]
        for i in (1, 3, 5):
            s, a, x, y, z = [sites[(i + k) % 6] for k in range(5)]
            rim = sites[6 + (i + 2) % 6]
            for field in (-1, 0, 1, 2):
                quiet = panel(rows[f"{i}/{field}/bypass"]["quiet"], chart)
                row = rows[f"{i}/{field}/both"]
                route, signed = track(row, quiet, chart, gain, offset, s)
                expected = {a: gain[x]} if gain[x] else {}
                assert signed[1] == expected
                assert signed[2] == ({x: gain[x]} if gain[x] else {})
                moving = tuple(
                    k
                    for k, p in enumerate(signed)
                    if p == {route[k]: gain[x]} and gain[x] != 0
                )
                summary[index, i, field] = moving
                if i != 5:
                    continue
                assert gain[x] == unit
                if field == 1:
                    assert route[3] == rim and signed[3] == {
                        x: unit - gain[rim],
                        rim: gain[rim],
                    }
                    continue
                assert route[3] == y
                if index == 0:
                    assert signed[3] == {y: unit}
                    if field == -1:
                        assert route[4] == z and signed[4] == {y: unit}
                    else:
                        assert route[4] == x and signed[4] == {x: unit}
                else:
                    assert signed[3] == {x: 2 * unit, y: -unit}
                if field == 2:
                    impacts = impact(row, quiet, chart, gain, offset, x, y, rim)
                    if index == 0:
                        assert impacts["off"][1] == {y: unit}
                        assert (
                            impacts["local"][1]
                            == impacts["ring"][1]
                            == {x: -unit, y: unit, rim: 2 * unit}
                        )
                        assert impacts["rim"][1] == {x: -unit, y: unit, rim: 3 * unit}
    assert summary[0, 5, 0] == summary[0, 5, 2] == (1, 2, 3, 4)
    assert summary[0, 5, -1] == (1, 2, 3) and summary[0, 5, 1] == (1, 2)
    # X, Y, Z are three consecutive distinct sites. For a nonzero real
    # linear combination to follow both X→Y and Y→Z, gains must coincide.
    point = [
        tuple(F(v[j]) * n for v, n in zip(PROFILES, (F(2, 5), F(2, 11)), strict=True))
        for j in (1, 2, 3)
    ]
    xy = [a - b for a, b in zip(point[0], point[1], strict=True)]
    yz = [a - b for a, b in zip(point[1], point[2], strict=True)]
    assert xy[0] * yz[1] - xy[1] * yz[0] == -F(8, 55)
    print(
        "Two displacements A→X→Y and return to X carry the full +2/5 first terminal contrast."
    )
    print(
        "On the same outgoing leg, the second contrast splits into +4/11 at X and −2/11 at Y."
    )
    print(
        "All 24 profile, source and field comparisons recover every signed transfer from independent local bids."
    )
    print(
        "Two impacts give the same outgoing jobs. Port-resolved accounting distinguishes the exterior payer."
    )
    print("For X→Y→Z, the two gain differences have determinant −8/55.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
