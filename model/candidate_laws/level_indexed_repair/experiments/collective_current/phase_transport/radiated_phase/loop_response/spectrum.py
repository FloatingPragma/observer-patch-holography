"""Validate grounded purchases, marginal crest columns and their modal support."""

from pathlib import Path
from runpy import run_path
from fractions import Fraction

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
RING, F = R["RING"], Fraction
SHAPES = (
    (1, 1, 1, 1, 1, 1),
    (2, 1, -1, -2, -1, 1),
    (2, -1, -1, 2, -1, -1),
    (1, -1, 1, -1, 1, -1),
)


def project(column):
    return tuple(
        F(sum(c * v for c, v in zip(shape, column, strict=True)), 40 * shape[0])
        for shape in SHAPES
    )


def check_jobs(chart, state, bids, workers=RING):
    result = {}
    for (src, dose), trial in bids.items():
        pages = {int(u): bytes.fromhex(w) for u, w in trial["pages"].items()}
        R["matching"](chart, pages)
        out = []
        for j, u in enumerate(workers):
            stock, hand = state[j]
            if u == src:
                stock += dose
            if u in RING:
                (ext,) = set(chart[u][0]) - set(RING)
            else:
                (ext,) = set(chart[u][0]) & set(RING)
            enrolled = 0
            for word in pages[u]:
                if word % 8 >= 3:
                    stock += 1
                else:
                    assert hand == word % 8 and stock >= 2
                    enrolled += chart[u][0][hand] == ext
                    hand = (hand + 1) % 3
                    stock -= 1
            assert [stock, hand] == [trial["stock"][j], trial["hand"][j]] and stock in (
                0,
                1,
            )
            out.append(enrolled)
        assert all(
            all(w % 8 >= 3 for w in book)
            for u, book in pages.items()
            if u not in workers
        )
        result[src, dose] = tuple(out)
    return result


def subtract(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def run():
    face = R["load"](HERE / "books.json.gz")
    readings = R["load"](HERE / "pulses.json.gz")
    assert face.keys() == readings.keys()
    for key, arms in face.items():
        rows = {}
        for arm, case in arms.items():
            chart = {int(u): v for u, v in case["charts"].items()}
            original = {int(u): bytes.fromhex(w) for u, w in case["pages"].items()}
            for tag, panel in case["meters"].items():
                state = []
                for i, u in enumerate(RING):
                    n = panel["lengths"][str(u)]
                    local = original[u][:n]
                    stock, hand = case["initial"][str(u)]
                    issues = sum(w % 8 < 3 for w in local)
                    state.append([stock + len(local) - 2 * issues, (hand + issues) % 3])
                assert state == list(
                    map(list, zip(panel["stocks"], panel["hands"], strict=True))
                )
                menu = {
                    (None, 0): panel["bids"]["None/0"],
                    (RING[0], 1): panel["bids"][str(RING[0]) + "/1"],
                }
                menu.update({(u, 40): panel["bids"][str(u) + "/40"] for u in RING})
                payout = check_jobs(chart, state, menu)
                for j, u in enumerate(RING):
                    impulse = [40 * int(v == u) for v in RING]
                    assert subtract(payout[u, 40], payout[None, 0]) == R["green"](
                        impulse
                    )
                    assert menu[u, 40]["stock"] == menu[None, 0]["stock"]
                    assert menu[u, 40]["hand"] == menu[None, 0]["hand"]
                measured = readings[key][arm][tag]
                assert set(measured) == {"pass", "withhold", "restore"}
                normal = measured["pass"]
                for u, tail in normal["arrivals"].items():
                    n = panel["lengths"][u]
                    words = bytes.fromhex(tail)
                    assert original[int(u)][n - len(words) : n] == words
                assert normal["state"] == state
                assert (
                    normal["bids"]["0"] == menu[None, 0]
                    and normal["bids"]["40"] == menu[RING[0], 40]
                )
                for setting, part in measured.items():
                    groups = range(41) if setting == "pass" else (0, 1, 17, 39, 40)
                    assert set(map(int, part["bids"])) == set(groups)
                    out = check_jobs(
                        chart,
                        part["state"],
                        {(RING[0], int(k)): v for k, v in part["bids"].items()},
                    )
                    rows[arm, tag, setting] = {k: out[RING[0], k] for k in groups}
                    if setting == "restore":
                        assert (
                            part["arrivals"] == normal["arrivals"]
                            and part["state"] == state
                        )
                        assert all(
                            normal["bids"][k] == b for k, b in part["bids"].items()
                        )
                before = bytes.fromhex(normal["arrivals"][str(R["ANCHOR"])])
                held = bytes.fromhex(measured["withhold"]["arrivals"][str(R["ANCHOR"])])
                assert before[:-1] == held
                dest = chart[R["ANCHOR"]][0][before[-1] % 8]
                genuine = arm in ("both", "swapped") and tag == "crest"
                assert dest == (RING[0] if genuine else 62742)
                # Verify the actual receipt from 62737 and unchanged two exterior
                # credits where the genuine third payment is removed.
                flank = RING[0]
                arrived = bytes.fromhex(normal["arrivals"][str(flank)])
                remaining = bytes.fromhex(measured["withhold"]["arrivals"][str(flank)])
                source_inlet = 3 + chart[flank][1].index(R["ANCHOR"])
                assert (
                    source_inlet in arrived
                ) == genuine and source_inlet not in remaining
                assert (
                    bytes(w for w in arrived if not genuine or w != source_inlet)
                    == remaining
                )
                if genuine:
                    assert len(arrived) == 3 and len(remaining) == 2
        for tag in ("crest", "trough"):
            blank = rows["blank", tag, "pass"]
            for arm in ("left", "right"):
                assert rows[arm, tag, "pass"] == blank
            for arm in ("both", "swapped"):
                marked = rows[arm, tag, "pass"]
                held = rows[arm, tag, "withhold"]
                for k in held:
                    assert held[k] == blank[k]
                if tag == "trough":
                    assert marked == blank
                    continue
                for k in range(40):
                    # Blank plus one real local grant reproduces every future
                    # meter word on ring and exterior, including final doors.
                    assert (
                        readings[key][arm][tag]["pass"]["bids"][str(k)]
                        == readings[key]["blank"][tag]["pass"]["bids"][str(k + 1)]
                    )
                delta = [subtract(marked[k], blank[k]) for k in range(40)]
                assert all(sum(v) == 1 for v in delta)
                column = tuple(map(sum, zip(*delta, strict=True)))
                assert column == (18, 7, 3, 2, 3, 7)
                assert project(column) == (F(1), F(1, 2), F(1, 4), F(1, 5))
                # The first and second marginal units reach different doors.
                assert delta[:2] == [(0, 1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0)]
        print(key, "pass, withheld and restored; measured crest gains 1, 1/2, 1/4, 1/5")
    return True


def moved_boundary():
    near = R["load"](HERE / "books.json.gz")
    wide = R["load"](HERE / "boundary.json.gz")
    assert near.keys() == wide.keys()
    active = (*RING, 62810)
    first = R["green"]((1, 0, 0, 0, 0, 0))
    opposite = R["green"]((0, 0, 0, 1, 0, 0))
    new = tuple(
        a + b * first[3] / (3 - opposite[3])
        for a, b in zip(first, opposite, strict=True)
    )
    assert new[0] - first[0] == F(1, 1020)
    for key, arms in wide.items():
        for tag in ("crest", "trough"):
            data = {}
            for arm, times in arms.items():
                panel = times[tag]
                src = near[key][arm]
                chart = {int(u): v for u, v in panel["chart"].items()}
                assert all(chart[int(u)] == v for u, v in src["charts"].items())
                start = []
                for u in active:
                    w = bytes.fromhex(src["pages"][str(u)])[
                        : src["meters"][tag]["lengths"][str(u)]
                    ]
                    k = sum(t % 8 < 3 for t in w)
                    n, h = src["initial"][str(u)]
                    start.append([n + len(w) - 2 * k, (h + k) % 3])
                assert panel["state"] == start
                bids = panel["bids"]
                doses = (
                    range(52)
                    if tag == "crest" and arm in ("both", "blank")
                    else (0, 1, 51)
                )
                assert set(map(int, bids)) == set(doses)
                count = check_jobs(
                    chart, start, {(RING[0], k): bids[str(k)] for k in doses}, active
                )
                data[arm] = {k: count[RING[0], k] for k in doses}
                closed = subtract(data[arm][51], data[arm][0])
                assert tuple(F(n, 51) for n in closed[:6]) == new
                assert closed == (23, 9, 4, 3, 4, 9, 1)
                assert (
                    bids["0"]["stock"] == bids["51"]["stock"]
                    and bids["0"]["hand"] == bids["51"]["hand"]
                )
                # Exactly one complete additional turn of promoted 62810.
                h = active[-1]
                for k in range(3):
                    dif = sum(
                        b % 8 == k for b in bytes.fromhex(bids["51"]["pages"][str(h)])
                    ) - sum(
                        b % 8 == k for b in bytes.fromhex(bids["0"]["pages"][str(h)])
                    )
                    assert dif == 1
            for k in (0, 1, 51):
                assert data["blank"][k] == data["left"][k] == data["right"][k]
                assert data["both"][k] == data["swapped"][k]
                if tag == "trough":
                    assert data["both"][k] == data["blank"][k]
            if tag == "crest":
                delta = [subtract(data["both"][k], data["blank"][k]) for k in range(51)]
                for k in range(51):
                    assert (
                        arms["both"][tag]["bids"][str(k)]
                        == arms["blank"][tag]["bids"][str(k + 1)]
                    )
                assert tuple(map(sum, zip(*delta, strict=True))) == (
                    23,
                    9,
                    4,
                    3,
                    4,
                    9,
                    1,
                )
        print(
            key,
            "moving the opposite absorber shifts the actual crest source response by 1/1020",
        )


if __name__ == "__main__":
    assert __debug__
    run()
    moved_boundary()
