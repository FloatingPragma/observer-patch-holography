"""Date successive real acknowledgements and predict the third clock transfer."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
calibrate = run_path(str(HERE / "calibration.py"))["calibrate"]


def payments(tape, op, mask=0):
    return [j for j, b in enumerate(tape) if b % 8 == op and b & mask == mask]


def transfer(shot, chart, *, common=False):
    p = shot["path"]
    mode = shot["mode"]
    books = {int(h): bytes.fromhex(t) for h, t in shot["words"].items()}
    recv = {}
    issue = {}
    for h in p:
        for v in chart[h][0]:
            if v not in chart:
                continue
            for a, b in ((h, v), (v, h)):
                op = chart[a][0].index(b)
                inc = 3 + chart[b][1].index(a)
                issued = [books[a][j] // 8 for j in payments(books[a], op)]
                landed = [books[b][j] // 8 for j in payments(books[b], inc)]
                assert issued == landed
                issue[a, b] = op
                recv[b, a] = inc
    caller, target = p[0], p[-1]

    def stamps(site, peer, bit):
        tape = books[site]
        ins = [3 + i for i, h in enumerate(chart[site][1]) if h in chart]
        face = recv[site, peer]
        landed = payments(tape, face, bit)
        face_ticks = payments(tape, face)
        exact = [face_ticks.index(j) + 1 for j in landed]
        frames = []
        if common:
            # Actual support for the chosen clock: every receive burst is a
            # complete sweep in strict local priority order, including the
            # final sampled tick, at both stations, on all three routes.
            from itertools import groupby

            bursts = [
                list(g)
                for incoming, g in groupby((x % 8 for x in tape), lambda x: x >= 3)
                if incoming
            ]
            assert all(b == ins for b in bursts)
            last = payments(tape, ins[-1])
            frames = [1 + sum(i < j for i in last) for j in landed]
            assert frames == exact
        return landed, exact

    ack, a = stamps(caller, p[1], 16)
    query, b = stamps(target, p[-2], 8)
    launches = payments(books[caller], issue[caller, p[1]], 8)
    answers = payments(books[target], issue[target, p[-2]], 16)
    count = 3 if mode == "break" else 33
    assert len(ack) == len(answers) == count
    assert len(query) == len(launches) == count + (mode == "break")
    assert all(u < v for u, v in zip(launches, ack))
    assert all(u < v for u, v in zip(ack, launches[1:]))
    # Every reported request and answer had to be heard before each next
    # relay could send it. The return and the following challenge alternate.
    for step, bit in ((p, 8), (p[::-1], 16)):
        for before, h, after in zip(step, step[1:], step[2:]):
            heard = payments(books[h], recv[h, before], bit)
            sent = payments(books[h], issue[h, after], bit)
            assert len(heard) == len(sent) and all(x < y for x, y in zip(heard, sent))
            assert all(x < y for x, y in zip(sent, heard[1:]))
    all_out = payments(books[target], issue[target, p[-2]])
    waits = [
        sum(incoming < idx < outgoing for idx in all_out)
        for incoming, outgoing in zip(query, answers)
    ]
    assert set(waits) == {int(mode == "wait")}
    delta = len(p) - 1 + waits[0]
    assert {n - m for m, n in pairwise(a)} == {delta}
    assert {n - m for m, n in pairwise(b)} == {delta}
    if mode == "break":
        assert len(payments(books[caller], recv[caller, p[1]])) - a[-1] >= 8
    # Read two exchanges, then apply that translation to every later
    # exchange. The corrected round-trip span and offset use the actual
    # extra mirror turns. The prompt meter sets zero additional hold.
    fit = calibrate(a, b[:count], waits)
    assert fit.mirror_ticks_per_caller_tick == 1
    assert fit.prompt_round_trip == len(p) - 1
    return fit.radar_distance(), fit.mirror_origin, len(a) - 1


def check_estimator():
    # Synthetic unequal-rate controls exercise a case outside the native runs.
    acknowledgements = [0, 4, 9, 13, 18]
    detections = [0, 7, 15, 25, 33]
    holds = [0, 0, 2, 0, 2]
    fit = calibrate(acknowledgements, detections, holds)
    assert fit.mirror_ticks_per_caller_tick == 2 and fit.mirror_origin == 3
    assert fit.radar_distance() == 2 and fit.caller_date(7) == 2
    try:
        calibrate(acknowledgements, [*detections[:-1], 34], holds)
    except ValueError:
        return
    raise AssertionError("A mismatched held clock reading passed calibration")


def main():
    check_estimator()
    panel = load(HERE.parents[4] / "late.json.gz")["2"]
    small = {int(h): v for h, v in panel["chart"].items()}
    all_cases = 0
    for level, name in (
        (2, "series"),
        (202, "fork"),
        (2, "triangle-2"),
        (202, "triangle-202"),
    ):
        ds = load(HERE / f"{name}.json.gz")
        if level == 2:
            cases = ds
            chart = small
            homes = (276, 283, 440)
        else:
            chart = {int(h): v for h, v in ds["chart"].items()}
            cases = {k: v["pulses"] for k, v in ds["cases"].items()}
        for key, trials in cases.items():
            common = name.startswith("triangle")
            if common:
                assert all(shot["fund"] == trials[0]["fund"] for shot in trials)
            table = {}
            for shot in trials:
                data = transfer(shot, chart, common=common)
                table[shot["path"][0], shot["path"][-1], shot["mode"]] = data
                all_cases += 1
            for (u, v, mode), (dist, offset, n) in table.items():
                assert table[u, v, "on"][:2] == (dist, offset)
                assert table[v, u, mode][0] == dist
            if common:
                if level == 202:
                    y, f, o, _ = ds["cases"][key]["homes"]
                    homes = (f, y, o)
                hub, left, right = homes
                assert all(
                    table[v, u, "on"][1] == -table[u, v, "on"][1] for u, v, _ in table
                )
                forecast = table[hub, right, "on"][1] - table[hub, left, "on"][1]
                assert all(
                    table[left, right, mode][1] == forecast
                    for mode in ("on", "wait", "break")
                )
                print(level, key, "third-clock correction", forecast, "pilot periods")
    print(
        all_cases,
        "acknowledged trains checked against both endpoint clocks and all route receipts",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
