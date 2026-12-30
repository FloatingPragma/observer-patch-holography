"""Check the price at the observed flight cuts and date the positions on that instrument."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE.parent / "read.py"))
LEGS = HERE.parents[1] / "leg_times"
PHASE = run_path(str(LEGS / "phases.py"))
R = PHASE["R"]
GET = R["M"]["load"]
P = R["PREFIX"]


def retirement(snap, branch, case, chart):
    motors = case["motors"]
    words = branch["book"]
    data = [{"words": words}]
    _, pairs, _ = P["streams"](data, chart, ())
    assert all(dest is not None for _, _, dest, _ in pairs)
    counts = Counter()
    blocks = branch["retired"]
    for i in range(0, len(blocks), 3):
        payments = blocks[i : i + 3]
        m = payments[0][0]
        assert m in motors and all(row[0] == m for row in payments)
        assert [r[1] for r in payments] == chart[str(m)]["doors"]
        counts[m] += 1
        for _, v, c, d in payments:
            u = str(v)
            tk = (0, m, v, counts[m])
            assert pairs[tk]["send"][1] == pairs[tk]["receive"][1]
            _, credit, debit = snap["local"][u]
            span = c - credit + d - debit
            prefix = bytes.fromhex(words[u])[:span]
            assert len(prefix) == span and sum(b % 8 >= 3 for b in prefix) == c - credit
            assert sum(b % 8 < 3 for b in prefix) == d - debit
            slot = 3 + chart[u]["incoming"].index(m)
            assert sum(b % 8 == slot for b in prefix) == counts[m]
    assert [
        counts[m] + k for m, k in zip(motors, snap["motor_turns"], strict=True)
    ] == [10, 10, 10]
    for home, tape in words.items():
        hand = snap["local"][home][0]
        for raw in bytes.fromhex(tape):
            if raw % 8 < 3:
                assert raw % 8 == hand
                hand = (hand + 1) % 3


def price(snap, members, chart):
    def book(fork):
        return {str(h): fork["book"].get(str(h), "") for h in snap["watched"]}

    assert set(snap["arms"]) == {"zero", *map(str, members)}
    return {
        "local": {str(h): snap["local"][str(h)] for h in snap["watched"]},
        "blank": book(snap["arms"]["zero"]),
        "columns": {"96": {str(h): book(snap["arms"][str(h)]) for h in members}},
    }


def wait_records(shot, chart, stations, motors):
    x, y, z = stations
    data = [{"words": shot["words"]}]
    frames, tickets, _ = P["streams"](data, chart, ())
    a = tickets[0, x, y, 1]["receive"][0]
    b = tickets[0, y, z, 1]["send"][0]
    middle = [
        (tk[1], inc) for n, (s, tk, inc, _) in frames.items() if s == y and a < n < b
    ]
    assert middle == [(motors[1], True)]
    _, _, top, parents, _ = P["R"]["clock_order"](data, chart, ())
    future = set()
    past = set()
    for n in top:
        if n == a or any(pr in future for pr in parents[n]):
            future.add(n)
    for n in reversed(top):
        if n == b or n in past:
            past.update(parents[n])
    interval = (future & past) - {a, b}
    assert len(interval) == 1 and all(frames[n][0] == y for n in interval)


def main():
    archive = GET(HERE / "books.json.gz")
    unclocked = GET(HERE.parent / "books.json.gz")
    mounted = GET(LEGS / "books.json.gz")
    oldcuts = GET(LEGS / "cuts.json.gz")
    relay = GET(LEGS / "witness/books.json.gz")["14"]
    assert archive["14"] == archive["18"]
    box = archive["14"]
    chart = box["roster"]
    old = unclocked["14"]
    base = mounted["14"]
    for arm, paths in box["prices"].items():
        for name, snaps in paths.items():
            h = int(name)
            primary = h != 12
            run = base["trials"][arm]
            case = run["continuation"][name]
            free = old["trials"][arm]["continuation"][name]
            members = free["stations"]
            c, x, y, v, f = members
            z = f if arm == "C3" else v
            assert case["stations"] == [x, y, z] and x == h
            reference = free["cuts"]["launch"]
            base_doors = LIVE["marginal_doors"](reference, members, old["roster"])["96"]
            base_dist = LIVE["METER"]["calibration"](reference, members, old["roster"])[
                96
            ]
            vectors = []
            distances = []
            for stage, s in (("1", y), ("2", z)):
                snap = snaps[stage]
                assert snap["bids"] == run["opening_bids"]
                assert all(
                    case["shots"]["flight"]["words"].get(u, "").startswith(w)
                    for u, w in snap["prefix"].items()
                )
                _, tickets, _ = P["streams"]([{"words": snap["prefix"]}], chart, ())
                assert (0, x, y, 1) in tickets and ((0, y, z, 1) in tickets) == (
                    stage == "2"
                )
                if stage == "2":
                    archived = oldcuts["14"][arm][name]["flight"]
                    assert (snap["prefix"], snap["bids"], snap["motor_turns"]) == (
                        archived["words"],
                        archived["bids"],
                        archived["turns"],
                    )
                for branch in snap["arms"].values():
                    retirement(snap, branch, case, chart)
                frame = price(snap, members, chart)
                vectors.append(LIVE["marginal_doors"](frame, members, chart)["96"])
                distances.append(
                    LIVE["METER"]["calibration"](frame, members, chart)[96]
                )
            assert vectors[0] == vectors[1] and distances[0] == distances[1]
            ds = distances[0]
            calls = (x, y, z)
            radii = [ds[c, u] for u in calls]
            nchanged = sum(
                ds[a, b] != base_dist[a, b]
                for j, a in enumerate(members)
                for b in members[:j]
            )
            ndoors = sum(vectors[0][str(a)] != base_doors[str(a)] for a in members)
            expected = (
                {
                    "C3": (378, 341, 282, 10),
                    "direct": (377, 339, 363, 8),
                    "blank": (375, 340, 363, 6),
                }
                if primary
                else {
                    "C3": (314, 283, 341, 0),
                    "direct": (312, 283, 189, 0),
                    "blank": (313, 285, 192, 0),
                }
            )
            assert tuple(288 * q for q in radii) == expected[arm][:3]
            assert nchanged == expected[arm][3] and ndoors == (5 if primary else 0)
            models = (
                [PHASE["stronger"](arm, j) for j in range(1 + (arm == "C3"))]
                if primary
                else [R["witness"](12, arm, j) for j in range(1 + (arm != "C3"))]
            )
            forms, equal, (top, parents, dates), _ = PHASE["joined"](
                base, oldcuts["14"], arm, name
            )
            readings = []
            for fit in models:

                def dot(row):
                    return sum(v * w for v, w in zip(row, fit, strict=True))

                assert all(dot(row) > 0 for row in forms) and all(
                    dot(row) == 0 for row in equal
                )
                P["R"]["extend_dates"](
                    top, parents, {k: dot(row) for k, row in dates.items()}
                )
                spans = (fit[6] - fit[5], fit[7] - fit[6])
                sign = R["work_sign"](radii, spans)
                readings.append((spans[1] / spans[0], sign))
            assert [s for _, s in readings] == (
                [-1, 1] if (primary == (arm == "C3")) else [1]
            )
            zero = LIVE["thresholds"](radii)
            print(
                h % 1000000,
                arm,
                expected[arm][:3],
                "scores changed",
                nchanged,
                "marginal door vectors changed",
                ndoors,
                "critical ratio",
                round(float(zero[0]), 6) if zero else "turn",
                "readings",
                readings,
            )
            if primary and arm == "C3":
                for k, val in relay["trials"][arm]["continuation"][name][
                    "observations"
                ].items():
                    if k != "withhold":
                        wait_records(
                            val["shot"], chart, case["stations"], case["motors"]
                        )
                wait_records(
                    case["shots"]["flight"], chart, case["stations"], case["motors"]
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
